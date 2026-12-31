**Qué se ha construido:** la cuenta que une la regla del top con el contenido ligero de una cuerda. Dice, para n familias extra de tipo 5 + 5̄ a una masa M, qué top, qué Higgs y qué 1/α salen, y qué freno oculto los acepta.
**Qué predicción o elección cambia:** el top *no elige* el contenido ligero: con el Higgs a 125 GeV, su masa depende casi solo de la escala de los supercompañeros, y pide unos 4 × 10⁷ GeV o más. El contenido lo elige el freno. A los sitios 2 y 3 se les puede pedir ya un presupuesto escrito.
**Qué es nuevo y qué es comprobación:** nuevos en este repositorio, el top frente a n y M, y su cruce con el freno. Conocido: que la masa del Higgs limita la escala de supercompañeros muy pesados ([1108.6077](https://arxiv.org/abs/1108.6077), abierto el resumen). Comprobación: sin materia extra salen los números de `build-topbottom` y de la tabla del freno.
**Elegido y calculado:** elegidos, n, M, la escala de los supercompañeros m_S, el acoplo √2 g y el gravitino a la misma masa m_S. El reparto de los Higgs se fija con la masa del Higgs, y las masas de un octeto y un triplete, para que las fuerzas se encuentren. Calculados, el top y 1/α.

# build-m70test: lo que el top pide al contenido ligero

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17678 a R17682 y R17735 a R17737, solo propuestas. Un autor, un programa, sin lector. Programa: [build_m70test.py](../scripts/build_m70test.py). Salida: [build_m70test.txt](../data/build_m70test.txt), [build_m70test.json](../data/build_m70test.json). Viene de [build-topbottom](build-topbottom.md) y [build-brake](build-brake.md). *No calcula nada de M70*: el sitio 2 la cerró antes de empezar.

## 1. Una página para el propietario

**Paso 1. La pregunta.** Una cuerda trae a menudo familias de más. Cambian lo fuertes que son nuestras fuerzas arriba, en la cuerda. ¿Cambian también la masa del top? ¿Se puede descartar una cuerda por eso?

**Paso 2. Cómo se calcula.** La regla da el acoplo del top en la cuerda, √2 veces nuestra fuerza g. Lo bajo hasta nuestra energía contando las familias extra. Hay dos Higgs, y el reparto entre ellos,

  reparto = valor del Higgs del top ÷ valor del otro,

se elige para que el Higgs pese 125 GeV. El top sale solo.

**Paso 3. Lo que sale.** El top casi no se entera de las familias extra:

| Supercompañeros | Top sin familias extra | Top con 1 a 4 familias extra | Medido |
|---|---:|---:|---:|
| 10⁶ GeV | 180,3 | 180,4 a 181,3 | 172,6 |
| 10⁷ GeV | 177,7 | 177,5 a 177,9 | 172,6 |
| 10⁸ GeV | 175,7 | 175,0 a 175,8 | 172,6 |

*(En unos pocos casos el reparto baja de 1; ver el paso 8.)*

**Paso 4. Por qué.** Más familias dan un acoplo del top mayor. Pero entonces el Higgs saldría pesado, y el reparto baja para compensarlo. El top es acoplo por valor: sube uno, baja el otro, y el producto queda igual. *El Higgs ata al top.*

**Paso 5. Lo que pide el top.** Cuanto más pesados los supercompañeros, más baja el top: unos 2 GeV cada vez que m_S se multiplica por diez. Con mi margen de 4 GeV hace falta m_S de unos 4 × 10⁷ GeV o más.

**Paso 6. Lo que pide el freno.** Aquí sí cuentan las familias. Cada una baja 1/α unas 0,37 unidades por cada factor diez entre su masa y la cuerda. Lo que importa es un solo número:

  gasto = familias extra × factores de diez entre M y la cuerda (5 × 10¹⁷ GeV)

Con supercompañeros a 10⁸ GeV:

| Fuerza oculta | 1/α que pide | Gasto que acepta | Ejemplo |
|---|---:|---:|---|
| SU(4) | 28,7 | casi nada, y muy justo | ninguna familia extra |
| SU(3) | 22,0 | de 6 a 16 | una a 10¹⁰ GeV, o tres a 10¹⁴ GeV |
| SU(2) | 15,2 | de 25 a 31 | tres a 10⁸ GeV |

**Paso 7. ¿Hay una región común?** Con las reglas que escribí antes, *un solo punto de 63*: ninguna familia extra, supercompañeros a 10⁸ GeV y una SU(4) oculta. Pasa por poco.

**Paso 8. Una regla mía que se puede discutir.** Exigí un reparto de 1 o más. A 10⁸ GeV casi todos los puntos chocan con ese borde. Si se permite algo menos, de 0,8 a 1, pasan *doce puntos*, con las tres fuerzas ocultas. **Esto lo miré después de ver la tabla.** Un reparto menor que 1 pide que los dos Higgs tengan masas distintas en la cuerda. Es una elección más.

**Qué me llevo.** El top fija la escala, no el contenido. La cuerda tiene que dar supercompañeros a 4 × 10⁷ GeV o más, y un gasto que case con su fuerza oculta.

## 2. Lo escrito antes de calcular

Subido en el commit 2220ef17, sin cambios desde entonces.

| Prueba | Pasa si |
|---|---|
| Top | a 4 GeV o menos de 172,6 |
| Higgs | un reparto de 1 a 40 da 125,1 ± 2 GeV |
| Freno | 1/α a 1,3 o menos (SU(2)), 2 (SU(3)) o 2,7 (SU(4)) de lo pedido |
| Cálculo fiable | 1/α ≥ 5 en la cuerda |

**Lo que esperaba y lo que salió.** Esperaba que el top subiera unos GeV con más familias. *No sube si el Higgs se respeta.* A reparto fijo sí: a 10⁸ GeV y reparto 1 pasa de 176 a 192. Esperaba también la región común en n pequeño o M alta. Con el reparto de 1 o más, así es.

## 3. La cuenta

- **Tramo alto.** Dos lazos en las tres fuerzas y en los acoplos de top, bottom y tau. La materia extra entra en las fuerzas y en los términos g⁴ de los acoplos. *No se le da ningún acoplo al top.*
- **Tramo bajo, ajuste en m_S y masa del Higgs:** los de `build-topbottom`.
- **Encuentro de las fuerzas.** Un octeto y un triplete, con las masas que hagan falta. Salen a 10¹⁰–4 × 10¹¹ y 10⁹–10¹¹ GeV. *Son dos números puestos por dos condiciones.*
- **Freno:** la fórmula de `build-brake`, con dos copias y sin rebaja por materia oculta.

| Control | Aquí | Antes |
|---|---:|---:|
| Top sin extra, octeto ni triplete, 10⁶ GeV | 179,8 | 180 |
| Lo mismo, 10⁸ GeV | 175,6 | 176 |
| 1/α que pide SU(2) a 10⁶, 10⁷ y 10⁸ GeV | 18,0; 16,6; 15,2 | iguales (`build-m70two`) |
| Pasos de integración, 60 frente a 400 | 10⁻¹⁰ | – |

## 4. La tabla (R17678 a R17682, numérico)

1/α en la cuerda. Entre paréntesis, la fuerza oculta que lo acepta.

| n | M | m_S = 10⁶ | m_S = 10⁷ | m_S = 10⁸ |
|---|---|---|---|---|
| 0 | – | 24,1 | 25,2 (3) | 26,2 (4) |
| 1 | m_S | 19,6 | 21,1 | 22,3 (3) |
| 1 | 10¹⁰ | 21,2 | 22,2 (3) | 23,2 (3) |
| 1 | 10¹² | 21,9 | 23,0 (3) | 24,0 (3) |
| 1 | 10¹⁴ | 22,7 | 23,8 (3) | 24,7 |
| 1 | 10¹⁶ | 23,5 | 24,5 (3) | 25,5 |
| 2 | m_S | 15,0 | 16,8 (2) | 18,5 |
| 2 | 10¹⁰ | 18,2 (2) | 19,2 | 20,1 (3) |
| 2 | 10¹² | 19,7 | 20,8 | 21,7 (3) |
| 2 | 10¹⁴ | 21,3 | 22,3 (3) | 23,3 (3) |
| 2 | 10¹⁶ | 22,8 | 23,9 (3) | 24,8 |
| 3 | m_S | 10,2 | 12,4 | 14,5 (2) |
| 3 | 10¹⁰ | 15,1 | 16,2 (2) | 17,0 |
| 3 | 10¹² | 17,5 (2) | 18,5 | 19,4 |
| 3 | 10¹⁴ | 19,8 | 20,9 | 21,8 (3) |
| 3 | 10¹⁶ | 22,1 | 23,2 (3) | 24,2 |
| 4 | m_S | 4,8 | 7,7 | 10,3 |
| 4 | 10¹⁰ | 11,9 | 13,0 | 13,8 |
| 4 | 10¹² | 15,2 | 16,3 (2) | 17,1 |
| 4 | 10¹⁴ | 18,3 (2) | 19,4 | 20,3 (3) |
| 4 | 10¹⁶ | 21,5 | 22,5 (3) | 23,5 (3) |

- **El primer fallo.** A 10⁶ y 10⁷ GeV *todos* los puntos fallan el top, por 5 a 16 GeV. Hay cruces con el freno, pero no sirven.
- **A 10⁸ GeV con reparto de 1 o más** pasan el top y el Higgs dos puntos: sin familias extra (top 176,2) y con una a 10¹⁶ GeV (176,6). Solo el primero pasa el freno, a 2,5 unidades de un margen de 2,7.
- **Con reparto menor que 1** *(mirado después)*, a 10⁸ GeV pasan todo doce puntos:

| Fuerza oculta | Puntos (n, M) | Top | Reparto |
|---|---|---:|---:|
| SU(4) | sin familias extra | 175,7 | 0,99 |
| SU(3) | n = 1: 10⁸, 10¹⁰ y 10¹² | 175,7 | 0,93 a 0,96 |
| SU(3) | n = 2: 10¹⁰, 10¹² y 10¹⁴ | 175,7 | 0,91 a 0,96 |
| SU(3) | n = 3: 10¹⁴; n = 4: 10¹⁴ y 10¹⁶ | 175,7 | 0,93 a 0,96 |
| SU(2) | n = 3: 10⁸; n = 4: 10¹⁰ | 175,3 y 175,4 | 0,82 y 0,83 |

**Más arriba** *(mirado después, con reparto libre)*: el top baja a 174,9 GeV con m_S = 3 × 10⁸, a 174 con 10⁹ y a 173,3 con 3 × 10⁹. Con 10⁹ GeV el reparto es 0,89 sin familias extra. El freno pide allí 19,9 con SU(3) y 13,8 con SU(2).

## 5. Qué mueve el punto que pasa (n = 0, 10⁸ GeV)

| Qué muevo | Top (GeV) | Higgs de más (GeV) |
|---|---:|---:|
| Color medido ± 0,0009 | ±0,5 | ±0,3 |
| Acoplo × 0,9 o × 1,1 | −0,5; +2,4 | −0,8; +4,3 |
| Acoplo de una copia, g | −1,1 | −0,8 |
| Mezcla de stops en el acoplo | −0,5; +1,2 | −0,8; +2,0 |
| Mezcla de stops en el Higgs, la mayor | 0 | +2,4 |
| Gauginos veinte veces más ligeros (solo en las fuerzas) | +0,7 | +1,2 |

- El Higgs parte de 0,8 GeV de más y su margen es 2. *Varios de estos cambios lo sacan del margen*: el punto es frágil.
- Todos los puntos aciertan el top por arriba, de 2 a 4 GeV. Ninguno sale por debajo.
- **El top sigue sin probar la regla.** Con g en vez de √2 g cambia 1 GeV. Ya lo decía `build-topbottom`.

## 6. Límites

- Todos los supercompañeros a una sola masa, y el gravitino a la misma. El freno da los gauginos más ligeros.
- El margen del top, 4 GeV, incluye error de teoría puesto a ojo. Con 3 GeV haría falta m_S algo mayor de 10⁸ GeV y no pasaría *ningún* punto con reparto de 1 o más.
- Las familias extra no tocan al top ni al Higgs. Si una D se acopla a u y e a primer orden, la bajada cambia.
- Un gasto con octetos o tripletes de más no está en la tabla. El octeto y el triplete puestos son de masa elegida.
- La materia oculta ligera rebaja lo que pide el freno hasta 2,8 unidades en SU(2) y 4,2 en SU(3). Movería las casillas.
- La constante del freno sigue sin fuente ([build-const](build-const.md)). La región dice *qué pedir*, no que exista.

## 7. Títulos propuestos para el registro

| ID | Título | Estado |
|---|---|---|
| R17678 | Con el Higgs a 125 GeV y y_t = √2 g, de 0 a 4 familias 5 + 5̄ mueven el top menos de 1,1 GeV; lo fija m_S | numerical, dos lazos |
| R17679 | A un margen de 4 GeV, el top pide supercompañeros a unos 4 × 10⁷ GeV o más | numerical, interpolado entre 10⁷ y 10⁸ |
| R17680 | Con reparto de 1 o más, un solo punto de 63 pasa top, Higgs y freno: n = 0, 10⁸ GeV, SU(4) | numerical |
| R17681 | Con reparto entre 0,8 y 1 pasan doce puntos a 10⁸ GeV, con SU(2), SU(3) o SU(4) | numerical, mirado después |
| R17682 | Cada familia 5 + 5̄ baja 1/α unas 0,37 unidades por factor diez entre M y la cuerda; el freno a 10⁸ GeV acepta un gasto de 6 a 16 con SU(3) y de 25 a 31 con SU(2) | numerical; un lazo a mano |
| R17735 | El punto de SU(4) es frágil: el Higgs sale del margen con cambios corrientes | numerical |

R17736 a R17749 quedan libres.

**Línea para el mapa:** *El top pide supercompañeros a 4 × 10⁷ GeV o más, y no distingue el contenido. El freno sí: a 10⁸ GeV, SU(3) oculta con un gasto de 6 a 16, o SU(2) con 25 a 31.*

**Lo que se pide a una cuerda** (sitios 2 y 3), antes de resolver su vacío:

1. Contar las familias extra 5 + 5̄ y sus masas, y sumar el gasto.
2. Comparar con la fila de su fuerza oculta.
3. Que los dos Higgs puedan tener masas distintas en la cuerda, si el reparto debe bajar de 1.

**Siguiente paso exacto:** calcular el reparto en vez de elegirlo. Con masas de escalares iguales en la cuerda, la propia bajada separa los dos Higgs. Una cuenta dice si el reparto sale mayor que 1, y entonces la región SU(3) queda cerrada, o si puede bajar de 1.
