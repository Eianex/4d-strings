# build-whofirst: qué enciende primero cada una de las cinco cuerdas

1. **Qué se ha construido.** El orden en que cinco cuerdas sin supercompañeras encienden sus campos, con todos los campos dentro: 9:20, 10:19, 9:18, 8:20 y 15:1. Y una regla de dos columnas para el campo que rompe la fuerza de la derecha.
2. **Qué cambia.** *Ninguna de las cinco queda como base.* 9:20 es la única que mantiene el color, pero no tiene quien rompa la fuerza de la derecha. 10:19 sí lo tiene, y ese mismo campo rompe también el color.
3. **Nuevo:** el orden de 10:19 con masas exactas, neutros, Higgs, freno; que su primera caída no toca a ningún otro campo; que en ninguna de las cinco el freno tiene el producto de tres que protege el color. **Comprobación:** la regla de las dos columnas, que build-base encontró a la vez por su lado (91e47eba).

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18470 a R18475, solo propuestas. Un autor, sin lector. Datos: `data/build_whofirst.txt`. Código: `scripts/build_whofirst.py`. Hay un build-trio anterior con otro tema; no se ha tocado.

## Para el propietario, por pasos

**Paso 1. La pregunta.** Un campo con masa² negativa no se queda en cero: se enciende y baja la energía. Cada fuerza rota en el universo es un campo encendido. Importa *cuál se enciende primero*:

- si es neutro, no se rompe nada;
- si es el «freno», se rompe la fuerza de la derecha, que es lo que queremos;
- si es el Higgs, se rompe la fuerza débil, y demasiado pronto;
- si es otro campo con color, se rompe el color, y la cuerda no sirve.

**Paso 2. Por qué se miran grupos.** Un campo cargado encendido solo paga energía eléctrica. Un grupo con carga total cero no la paga, y puede caer sin límite. Por eso comparo la masa² media de cada grupo de carga cero. El más negativo gana a la larga.

**Paso 3. El resultado en 10:19, con masas exactas.** En unidades g² M_s²:

| orden | grupo | masa² media |
|---|---|---:|
| 1 | dos neutros iguales | −0,041 |
| 2 | Higgs con dos neutros | −0,016 |
| 3 | el freno con dos neutros | −0,012 |
| 4 | quarks y leptones izquierdos | −0,0004 |

Los neutros del orden 1 resbalan solos. No tienen ninguna carga que los demás noten, ni chocan con nadie a primer orden. *Caen, pero no cambian la masa de nadie.* Después va el Higgs, y el freno llega tercero.

**Paso 4. El freno tiene un defecto.** Es un campo con cuatro colores y dos sentidos: una tabla de 4 × 2. Hay dos maneras de encenderlo:

- *en una columna:* rompe la fuerza de la derecha y deja el color. Es nuestro mundo;
- *en dos columnas:* rompe también el color.

Con la misma cantidad encendida, las dos columnas pagan la mitad de energía. Si los neutros cubren las cargas sueltas, pagan la quinta parte. *La naturaleza de la cuerda elige dos columnas.*

**Paso 5. Qué lo arreglaría.** Un choque de tres campos: freno × freno × sextete de color. Ese choque vale cero con una columna y cuesta energía con dos. He mirado los frenos de las cinco cuerdas:

- con tres campos: ninguna lo tiene;
- con cuatro: 9:20 lo tendría por cargas, pero la mano derecha lo prohíbe;
- con seis: existe en las cinco, pero con campos pequeños espero que sea demasiado débil. *No he calculado su tamaño.*

**Paso 6. 9:20, la que mejor trata el color.** Enciende neutros, y nuestras fuerzas siguen enteras hasta φ² = 0,15 M_s². Ningún campo con color entra en sus siete grupos más bajos. Pero sus dos frenos tienen masa² positiva, +0,022 y +0,037, y los neutros no los bajan. *No se encienden.* La fuerza de la derecha solo se rompería junto con la débil, por el Higgs.

**Paso 7. Las cinco, en una tabla.**

| cuerda | enciende primero | nuestras fuerzas, enteras hasta φ² | freno | decisión |
|---|---|---|---|---|
| 9:20 | neutros, −0,029 | 0,15 | no se enciende | no es base; buen ejemplo de color a salvo |
| 10:19 | neutros, −0,041; Higgs ya en 0,02 | menos de 0,02 | sí, rompe el color | descartada como base |
| 9:18 | sin decidir | 0,02, justo | débil | descartada como base |
| 8:20 | sin decidir; Higgs en 0,05 | 0,02 | casi cero | descartada como base |
| 15:1 | neutro de la división, −0,131, o Higgs | 0,15 | débil | descartada como base |

*Recomendación:* dejar las cinco y pedir a la cuerda siguiente dos cosas desde el principio: un freno negativo, y su choque de tres con un sextete. build-topgap añade otra razón: la fuerza de la derecha iguala las masas del top y del bottom.

## Cálculo

Masas: un lazo, unidades g² M_s². 9:20 y 10:19 exactas. Las 81 de 10:19 las calculó build-base con `build_loop20.py`; yo repetí 15 por separado y coinciden. 9:18, 8:20 y 15:1, por la regla de signos.

**1. Grupo más bajo con cada clase de campo** (D = F = 0, al menos un quinto del tamaño en esa clase; `table`). `numerical`

| | 9:20 | 10:19 | 9:18 | 8:20 | 15:1 |
|---|---:|---:|---:|---:|---:|
| masas | exactas | exactas | regla | regla | regla |
| solo neutros | −0,0294 | −0,0414 | −0,004 | −0,006 | +0,011 |
| freno (parte neutra) con neutros | no hay | −0,0175 | −0,002 | no hay | −0,013 |
| (4,1,2), cualquier parte | −0,0219 | −0,0302 | −0,005* | no hay* | −0,036 |
| (4,2,1) | −0,0202 | −0,0332 | −0,003* | no hay* | −0,036 |
| Higgs | −0,0233 | −0,0302 | −0,006* | ver abajo | −0,044 |
| sextete | −0,0133 | +0,0126* | −0,005* | 0,000* | −0,027 |
| media carga | −0,0157* | sin campos | sin campos | sin campos | sin campos |
| escondidos | −0,0131 | −0,0220* | −0,006* | no hay* | sin campos |
| cualquiera | neutros | neutros | Higgs, −0,006* | freno y Higgs, −0,010* | Higgs, −0,044 |

`*` búsqueda cortada a 300 ramas: el grupo verdadero puede ser más bajo. En 8:20 la fila del Higgs se cortó sin hallar grupo, y la última fila encontró uno que lo contiene: no es ausencia.

- Las filas con (4,2,1) o Higgs en 10:19 están llenas de los neutros de −0,041. Sin ellos se ven los valores del paso 3 (`rest`).
- **La regla falló aquí más de lo dicho.** Para esos neutros daba −0,017; lo exacto es −0,041. El error es 0,025, mayor que el 0,009 a 0,018 que yo daba. *Por eso el orden de 9:18 y 8:20 queda sin decidir,* y el de 15:1 entre neutro de la división y Higgs también.

**2. Descenso con todos los campos** (`build_eleven.py follow`, tope en Σφ²; `numerical`, mínimos locales con dos salidas por caso).

| cuerda | 0,02 | 0,05 | 0,15 | más |
|---|---|---|---|---|
| 9:20 | – | – | enteras | 0,3: Higgs; 0,6: Higgs |
| 10:19 | Higgs | Higgs | Higgs | 0,6: Higgs, tamaño fijo 0,034 |
| 9:18 | Higgs, valor ínfimo | Higgs | Higgs | – |
| 8:20 | enteras | Higgs | Higgs y color | – |
| 15:1 | enteras | enteras | enteras | – |

9:20 no se ha mirado en 0,02 ni en 0,05 en esta pasada. En build-eleven el color era claramente seguro solo hasta 0,05. En 0,15 el (4,2,1) queda en −0,0035 y el Higgs en −0,035: no se encienden porque los neutros bajan más deprisa, no porque sean positivos. *Si los neutros encontraran un fondo, se encenderían.*

**3. El freno de 10:19** (`rest`, `after`). `numerical`
- El grupo es 91 + 92 + 2 · 16 + 58 + 61: neutros −0,0286 dos veces, freno −0,0332 dos veces, parejas del freno +0,0259 dos veces. Media −0,0120.
- **Los neutros 91 y 92 son los que bajan el freno antes que el (4,2,1).** El (4,2,1) queda en −0,0004: cero dentro del error.
- No cura el Higgs. En esa dirección, hasta tamaño 1, quedan dobletes en −0,053. El producto freno × (4,2,1) × Higgs solo levanta una combinación.
- No cura la segunda columna: sigue en −0,033.
- Los neutros del orden 1 (83 a 86) no cambian ninguna segunda derivada de los demás campos, en tamaños de 0,02 a 0,6.

**4. Dos columnas** (`breaker`). Energía clásica por φ⁴ a tamaño fijo, con todas las fuerzas: 1/2 con una columna, 1/4 con dos. `numerical`, 14 frenos en cinco cuerdas. Sin las fuerzas U(1): 5/16 y 1/16, que es el «cinco veces» de build-base. `symbolic`, a mano. Un producto de tres con el sextete sumaría 1/2 a las dos columnas, más que la diferencia de 1/4. `heuristic`: con el acoplo de los productos de tres de estas cuerdas; no probado en un freno, porque no hay ninguno.

Menor producto freno × freno × sextete × neutros, hasta doce campos:

| freno | orden | mano derecha |
|---|---:|---|
| 10:19, 16 · 16 | 6 | permitido |
| 10:19, 58 · 61 | 4 | permitido |
| 9:20, 14 · 14 | 6 | permitido |
| 9:20, 94 · 94 | 4 | prohibido |

Los productos permitidos son solo por cargas y por la mano derecha; su tamaño no está calculado. 58 y 61 son la pareja del freno, con masa² positiva.

**5. 9:20 frente a la regla.** No la pasa: frenos positivos y sin producto de tres. Se puede forzar el freno en una dirección plana, con dos neutros que anulan la F del tercero. Con un quinto del tamaño en el freno la bajada es −0,013, contra −0,029 sin él: la cuerda no lo elige. `numerical`

**6. Fuerzas** (`forces`, un lazo, k_Y = 5/3, derecha rota en la escala de la cuerda; fallo en 1/α). `numerical`

| | masas libres | parejas a menos de un factor 100 de la cuerda | sin parejas |
|---|---:|---:|---:|
| 9:20 | 0,0, con 1/α = 30,9 | 5,3 | 6,3 |
| 9:20 sin las de la fuerza escondida | 1,8 | 5,5 | 6,3 |
| 10:19 | 0,0, con 1/α = 9,6 | 4,1 | 6,3 |

El 0,0 pide una pareja de quarks Q cerca de 1 TeV. Es masa elegida, no salida. Con los tamaños del descenso las parejas que pesan por productos de tres pesan como la cuerda: el fallo es de 5 a 6. Elegidos: dos o tres tipos de masa. Condiciones: dos. Reproducido: nada. No cuento escalares ni umbrales de la cuerda.

**7. Energía y familias.** V en M_s⁴, sin g²: 9:20 +0,0169; 10:19, 9:18 y 8:20 +0,0083; 15:1 +0,0143. `numerical`. Familias de escalares con color de más: 9:20 ninguna; las otras cuatro, una. Parejas Q de fermiones: 1, 2, 2, 3 y 3 (orden 9:20, 10:19, 9:18, 8:20, 15:1).

## Límites

- D = F = 0 se exige campo a campo: no cubre grupos donde dos productos se anulan entre sí, salvo en 9:20, punto 5.
- Ningún descenso tiene fondo: el tope lo pongo yo. «Enteras hasta» depende de ese tope y de los tamaños que he probado.
- 9:18, 8:20 y 15:1 van por la regla. No se gastan masas exactas en ellas, porque ya no son base.
- Los escalares de la división entran en los descensos, no en la tabla 1.

## Títulos propuestos

- R18470 `numerical`: 9:20 y 10:19 caen primero por neutros; orden de 10:19 con masas exactas.
- R18471 `numerical`: los neutros de la primera caída de 10:19 no cambian la masa de ningún otro campo, a cuarto orden clásico.
- R18472 `numerical`: un (4,1,2) solo prefiere dos columnas; 1/2 contra 1/4.
- R18473 `numerical`: ningún freno de las cinco cuerdas tiene producto de tres con un sextete.
- R18474 `numerical`: los frenos de 9:20 son positivos y su descenso no los enciende.
- R18475 `numerical`: fuerzas de 9:20, fallo 0,0 con masas libres y 5,3 o más con parejas pesadas.

## Siguiente paso exacto

Con `breaker` y `table`, antes de calcular masas, pasar a las cuerdas nuevas este filtro de dos líneas: ¿hay un producto freno × freno × sextete con tres campos?, ¿da la regla un freno más negativo que −0,03? Solo si las dos respuestas son sí, masas exactas.
