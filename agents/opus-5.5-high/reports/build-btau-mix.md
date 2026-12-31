**Qué se ha construido:** la matriz de masas completa de las parejas extra en dos soluciones nuevas de la cuerda 17 (A′ y B′), con F = 0 hasta términos de seis campos, y la subida de los acoplos con esas masas.
**Qué predicción cambia:** ninguna mejora de bottom ÷ tau. Sigue saliendo **1** y hace falta 0,71 a 0,73. Cambia el juicio sobre los puntos: con sus parejas extra, la hipercarga se hace infinita a 10¹³–10¹⁵ GeV, antes de la escala de la cuerda. **A′ y B′ no valen como están.**
**Nuevo y conocido; elegido y calculado:** nuevos en este repositorio, los puntos, la protección por un SU(2) oculto y el límite de masa de las parejas. Conocido: la materia extra acoplada solo por fuerzas baja el cociente necesario (arXiv:1702.00790, resumen leído). Calculado: todos los factores fijos. Elegido: cualquier mezcla que baje el 1.

# build-btau-mix · ¿Da la cuerda el factor 3/4 que le falta a bottom ÷ tau?

> **Corrección, 31 de diciembre de 2026 (`build-onlyus`).** Las masas de A′ y B′ se leyeron sin contar que los bosones pesados comen parejas: en la cuerda 17, dos L y dos e. Esas parejas se contaron como ligeras y los bosones no entraron en la subida de las fuerzas. Las frases sobre L y e sin masa «a cualquier orden» y las energías 4·10¹⁴ y 8·10¹² GeV (R17543, R17544) quedan **pendientes de repetir**; no deben usarse hasta entonces. La razón bottom/tau = 1 no depende de ello.

Un autor (opus-5.5-high, Opus 5.6), sin lector. Nivel árbol, con supersimetría. Sigue a [build-btau](build-btau.md). El encargo pedía el nombre `build-mix.md`, que ya usa un informe integrado sobre M30.

## 0. Lo que se fijó antes de calcular la mezcla

Escrito y subido en el commit 9bf77ab2:

- Ventana: 0,70 a 0,77. No se mueve.
- **Mezcla con menos elección:** la que ya fija el punto, con los valores encendidos y ningún campo nuevo.
- **Segunda:** un gemelo y dos valores iguales, que daría 1 ÷ √2 = 0,707. Solo cuenta si D = 0 o una simetría obliga a que sean iguales.
- Se publica el resultado, sea cual sea.

## 1. En una página

**Paso 1. El punto de partida.** El bottom y el tau nacen de los mismos tres valores del vacío. Por eso bottom ÷ tau = 1 en la cuerda. Para acabar en las masas medidas hace falta cerca de 3/4.

**Paso 2. Primera salida: el tamaño de los campos.** Los valores del vacío cambian un poco la normalización de cada campo, y eso reescala las masas. Los tres valores compartidos cambian igual al bottom y al tau, y se cancelan. Los demás dejan un factor entre 0,98 y 1,00. Va en la buena dirección, pero es veinte veces pequeño. *(Comprobado con código.)*

**Paso 3. Segunda salida: la mezcla.** Si el quark d bueno se mezcla con uno pesado, solo la parte ligera da masa:

masa del bottom = masa sin mezcla × (parte ligera del d)

Con los valores que ya están encendidos, la parte ligera del d es 0,9999 o más. El factor es 1.

**Paso 4. Por qué no hay una mezcla natural.** El d bueno y uno de los pesados son gemelos: los une una fuerza oculta de tipo SU(2). El electrón pesado y el bueno son gemelos de la misma fuerza. Si un valor gira al d, gira al electrón el mismo ángulo:

bottom ÷ tau = cos θ ÷ cos θ = 1

La fuerza oculta protege la igualdad. *(Comprobado con código en los dos puntos.)*

**Paso 5. Una mezcla que solo toca al d.** Existe. Pide encender un valor nuevo, y su tamaño no lo fija nada: el factor es un número elegido. Además, si se respeta F = 0, solo baja hasta **0,82** en A′ y 0,87 en B′. Los valores que llegan a 3/4 rompen F = 0 en un término de seis campos.

**Paso 6. Tercera salida: las parejas extra.** Las fuerzas crecen con la energía según la materia que hay. Cada pareja de color baja el cociente necesario. Cada pareja sin color lo sube, pero menos. Sumadas, lo mueven menos de un 1 % mientras los acoplos llegan sanos a la cuerda. No lo acercan a 1.

**Paso 7. Lo que sí decide.** En A′ y B′ quedan muchas parejas de leptones ligeras. Pesan tan poco porque su masa pide 7, 11, 20 o más valores pequeños multiplicados. Con ellas la hipercarga crece demasiado deprisa:

- A′: se hace infinita a unos 4·10¹⁴ GeV.
- B′: a unos 8·10¹² GeV.
- La cuerda está a 5·10¹⁷ GeV.

El cálculo no llega a la cuerda, así que ninguno de los dos puntos puede ser nuestro mundo. Hace falta que **ninguna pareja pese menos de unos 10¹⁵ GeV**.

**Qué decisión permite tomar.** Dejar de buscar el 3/4 en estos dos puntos. El siguiente punto se elige pidiendo primero que todas las parejas extra pesen, y la mezcla se lee después.

## 2. Tabla de efectos

| Efecto | Factor en bottom ÷ tau | ¿Fijado por la cuerda? | Estado |
|---|---|---|---|
| Normalización | A′ 0,979–1,000; B′ 0,981–0,996 | casi: quedan 9 y 8 tamaños libres | `numerical` |
| Mezcla con los valores encendidos | 1,0000 y 1,0000 | sí | `numerical` |
| Giro del gemelo por el SU(2) oculto | 1 (igual en d y en e) | sí, por simetría | `numerical` |
| Valor nuevo que solo toca al d, con F = 0 | de 0,82 (A′) o 0,87 (B′) a 1 | **no, elegido** | `numerical` |
| Lo mismo, rompiendo un término F de seis campos (A′) | de 0,30 a 1 | no, elegido | `numerical` |
| Valor nuevo que solo toca a L o a e | más de 1, mal sentido | no, elegido | `numerical` |

| Efecto | Cociente que hace falta | Estado |
|---|---|---|
| Sin parejas extra, desde las masas medidas | 0,734 (m_S 10⁶) y 0,711 (10⁸) | `numerical` |
| Una pareja a 10¹⁴ GeV | Q −0,5 %, u −0,1 %, d −0,2 %, L +0,04 %, e +0,1 % | `numerical` |
| Todas, ninguna por debajo de 10¹⁵ GeV | 0,735–0,737 y 0,712–0,714 | `numerical` |
| Con las masas estimadas de A′ y B′ | sin valor: los acoplos no llegan a la cuerda | `numerical` |
| Neutrino derecho del tau | −2,5 a −5 %: 0,72–0,70 y 0,69–0,68 | `heuristic` |

**Veredicto: la cuerda no da el 3/4 en estos puntos; da 1. Un valor elegido lo acerca hasta 0,82; el 3/4 pide romper F = 0.**

## 3. Cálculo

**F = 0.** Los puntos A y B de build-btau fallan más allá del tercer orden. A tiene 1 término de cuatro campos y 9 de seis que empujan 10 campos. B tiene 2 y 13, que empujan 14. Los más cercanos encontrados que cumplen F = 0 hasta seis campos, con el tamaño correcto del bottom, son:

| Punto | Campos encendidos | Comunes con el viejo | D |
|---|---|---|---|
| A′ | 27 | 25 | 10⁻¹⁶ |
| B′ | 26 | 24 | 7·10⁻¹⁵ |

Conservan los tres valores compartidos y bottom ÷ tau = 1. Sin pedir el tamaño, los puntos cercanos daban bottom ÷ top ≥ 0,57, muy lejos de 0,0105.

**Normalización.** Z = 1 + Σ r |S|² ÷ M_P², con

r = 1 − l (1 − 2γ) + l [ψ(l) + ψ(1 − w)]

donde l es el producto izquierdo de las cargas, w el derecho y ψ la función digamma. Sale de la amplitud de cuatro campos. Coincide con la amplitud cerrada a 8 cifras en tres casos.

**Mezcla.** El término propio del d bueno es de orden 4 y vale 2,6·10⁻⁴. El espejo ya está casado con masas de 2,5·10⁻² y 3,0·10⁻². De ahí la parte ligera de 0,9999. En los pasos anteriores la parte ligera salía 1 porque **se pidió**: se prohibieron los valores que casan al d, L o e buenos en primer orden.

**Valores que solo tocan al d.**

- A′: 325, 327, 328, 329. Solo el 328 respeta F = 0, y admite hasta 0,82. El 325 llega a 0,82, el 329 a 0,74 y el 327 a 0,30, pero cada uno rompe un término de seis campos.
- B′: 279, 281, 282, 283, todos con F = 0. El 281 admite hasta 0,87; los otros, hasta 0,95.
- La malla prueba ocho cocientes entre los dos valores, de 0,1 a 10, y se enciende un solo valor nuevo cada vez. No se ha encontrado simetría que iguale el valor nuevo y el viejo, que viven en sectores distintos.
- En A′, el valor 80 gira a la vez d y e. El d tiene además otro compañero pesado, y eso lleva el factor a 1 o más, nunca a menos.

**Masas de las parejas.** Hasta seis valores se calcula la matriz entera. Más allá se toma el término mayor de cada casilla, hallado con un programa entero, con el coeficiente √2 · 3,16ᵏ⁻¹ para k valores. En unidades de g_st M_P:

| Punto | Parejas | Más ligeras |
|---|---|---|
| A′ | d: 15 | 2·10⁻⁹, 6·10⁻¹⁴, 1·10⁻¹⁴ |
| A′ | L: 16 | 5·10⁻¹⁶, 2·10⁻²¹, 10⁻³⁰ |
| A′ | e: 10 | 2·10⁻⁹, 3·10⁻¹⁷, 7·10⁻³¹ |
| B′ | d: 15 | 10⁻¹⁴, 9·10⁻³⁰, 4·10⁻³¹ |
| B′ | L: 16 | tres sin masa a ningún orden |
| B′ | e: 10 | tres sin masa a ningún orden |

Las Q y las u extra pesan todas 10⁻² o más.

**Subida de los acoplos.** Dos lazos, desde las masas medidas. Las parejas más ligeras que m_S entran en m_S: eso favorece a los puntos.

| Punto | Hipercarga infinita, m_S 10⁶ | m_S 10⁸ |
|---|---|---|
| A′ | 3,7·10¹⁴ GeV | 1,9·10¹⁵ GeV |
| B′ | 7,5·10¹² GeV | 1,9·10¹⁴ GeV |
| Todas ≥ 10¹⁴ GeV | 2,7–2,8·10¹⁷ GeV | 3,8–3,9·10¹⁷ GeV |
| Todas ≥ 10¹⁵ GeV | llega a la cuerda | llega a la cuerda |

Control a un lazo, hecho aparte: 6,4·10¹⁴ y 1,3·10¹³ GeV (m_S 10⁶). Con todas las masas multiplicadas por 100 sigue fallando en los cuatro casos.

**Por qué el punto de partida es 0,734 y no 0,754.** Aquí se sube desde el top medido. En build-btau se imponía top = √2 g en la cuerda. La ventana ya cubría los dos.

**Aviso sobre el top.** Subiendo desde el top medido, y_top en la cuerda es 0,72 (10⁶) y 0,80 (10⁸). La regla pide 0,91 y 0,87. Con las parejas extra la diferencia crece, porque g sube.

**Neutrino derecho.** El campo 365 se acopla al L bueno y al Hu del top en primer orden, en los dos puntos. Se tomó un acoplo de g y de √2 g, y la masa que daría un neutrino de 0,05 eV (3 a 6·10¹⁴ GeV). Esa masa **no** sale de la cuerda: en A′ no aparece ningún término de masa para él con hasta cuatro valores, y en B′ hay uno con cuatro.

## 4. Límites

- F = 0 comprobado solo hasta seis campos.
- El coeficiente para k valores es un patrón visto en 4 y 6 campos (`heuristic`). Con fases al azar, las masas valen como orden de magnitud.
- "Sin masa a ningún orden" se refiere a los campos encendidos del punto. La ruptura de supersimetría puede dar masas del orden de m_S, y así se ha tratado.
- Junto a la explosión de la hipercarga, dos lazos dejan de ser fiables. El control a un lazo da la misma conclusión.
- Los tamaños son la solución de suma mínima, con valores desde 0,01 M_P. Quedan 9 y 8 direcciones libres. Mover las masas de todas las parejas por 100 no salva los puntos, pero no se han recorrido todas las direcciones.
- Umbrales de la propia cuerda, no incluidos.
- No se ha buscado en otras cuerdas ni en otros puntos.

## 5. Títulos propuestos para el registro

- **R17538** (`numerical`) String 17: points A and B of build-btau violate F = 0 at four and six fields; A′ (27 fields) and B′ (26) satisfy D = 0 and F = 0 up to six fields, keep the shared three values and bottom/tau = 1.
- **R17539** (`numerical`) Second-order normalisation from the four-field amplitude: shared values cancel in bottom/tau; the rest gives 0.98 to 1.00.
- **R17540** (`numerical`) At A′ and B′ the mixing fixed by the values that are on leaves light parts of at least 0.9999: factor 1.0000.
- **R17541** (`numerical`) The good d and e have heavy twins under the same hidden SU(2) root; the rotation is common and cancels in bottom/tau.
- **R17542** (`numerical`) Values that mix d only exist, but D = 0 leaves their size free; one such value with F = 0 up to six fields reaches 0.82 (A′) and 0.87 (B′) on the grid used, so 3/4 is neither fixed nor reached.
- **R17543** (`numerical`, coefficients `heuristic`) Extra-pair masses at A′ and B′; at B′ some L and e pairs have no mass term at any order in the values that are on.
- **R17544** (`numerical`) With those masses hypercharge diverges at 4e14 (A′) and 8e12 GeV (B′) for m_S = 1e6 GeV: both points excluded as they stand.
- **R17545** (`numerical`) With this matter content a common lower bound between 1e14 and 1e15 GeV on pair masses is needed to reach the string scale; then the needed bottom/tau moves by less than 1 %.
- **R17546** (`heuristic`) The right-handed neutrino of the tau exists at first order (field 365) and lowers the needed ratio by 2.5 to 5 %.

R17591 a R17600: sin usar.

## 6. Siguiente paso exacto

En la misma cuerda 17, añadir a `solve` la condición de que las 15 parejas d, 16 L y 10 e tengan masa con cuatro valores o menos, conservando los tres valores compartidos. Si hay solución, leer la parte ligera del d sin elegir nada. Si no la hay, la cuerda 17 queda fuera para esta construcción y se pasa a otra con menos parejas de leptones.

## 7. Repetir el cálculo

`scripts/build_btau_mix.py`: `check_curv`, `flat`, `band`, `pairs … 6`, `mixers`, `heavy`, `run`. Salidas en `data/build_btau_mix.txt`, puntos en `data/build_btau_mix_points.json`, masas en `data/build_btau_mix_masses.json`. Todo tarda unos dos minutos. Los órdenes `flat`, `repair` y siguientes piden la lista de cuerdas de `build_tau.py`. No se han ejecutado pruebas de pytest ni de Lean.
