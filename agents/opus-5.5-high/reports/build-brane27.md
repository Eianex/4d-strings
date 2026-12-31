**Qué se ha construido:** el punto de orden 27 con las fuerzas débiles derechas de las familias rotas a escalas distintas: ninguna, una, dos o las tres en la propia cuerda.
**Qué elección cambia:** el punto de orden 27 **se aparta** y la plaza 3 lo deja. El top no baja de 200 GeV en ningún caso calculado. Y aparece un fallo más hondo: la carga que da el 3 prohíbe la masa de los Higgsinos, las compañeras de los Higgs.
**Qué es nuevo y qué es comprobación:** nuevo aquí (sin haberlo buscado en la literatura), la tabla por familias rotas, el choque entre kaones y Higgs, y el tamaño máximo de esa masa en el punto. Conocido: que en estos modelos falta el término de masa de los Higgs, y que instantones de fuera del punto podrían darlo.

# build-brane27: el punto de orden 27, segunda pasada

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17904 a R17909 y R17950 a R17955, solo propuestas. Un autor, sin lector. Programa: [build_brane27_k.py](../scripts/build_brane27_k.py) (medio minuto). Salida: [build_brane27_k.txt](../data/build_brane27_k.txt). Sigue a [build-brane3](build-brane3.md).

## 1. La página corta

**Paso 1. La idea.** En este punto cada familia tiene su propia fuerza débil derecha. La de la primera familia ponía en peligro al protón. Propuse romperla ya en la cuerda. Llamo k al número de familias con esa fuerza rota desde el principio.

**Paso 2. Las fuerzas.** Cada familia que se rompe suma 6 a la pendiente que hace encajar las tres fuerzas. Empieza en −12:

| k | pendiente | ¿encajan? |
|---|---:|---|
| 0 | −12 | sí, supercompañeras a 2,5 × 10⁶ GeV |
| 1 | −12 + 6 = −6 | solo con supercompañeras a unos 3000 GeV o menos |
| 2 | −6 + 6 = 0 | piden 300 GeV: excluido |
| 3 | 0 + 6 = 6 | no |

*Romper una fuerza derecha salva al protón de la primera familia, pero hace demasiado fuertes a las otras dos.*

**Paso 3. El top.** Su acoplo lo fija el punto. Medido: 172,6 GeV.

| Caso | supercompañeras | top |
|---|---:|---:|
| k = 0 | 2,5 × 10⁶ GeV | 261 GeV |
| k = 0 | 2000 GeV | 207 GeV |
| k = 1 | 3000 GeV | 250 GeV |
| k = 1 | 1000 GeV | 228 GeV |

Bajaría si el Higgs ligero fuera solo en parte el de la tercera familia. Haría falta una parte de 0,47 a 0,81. El resto tendría que ser Higgs de las otras familias, y entonces el charm o el up pesarían casi como el top.

**Paso 4. Los Higgs.** ¿Hay una razón para que solo uno quede ligero? *La carga trabaja al revés.* Los nueve dobletes sin color (tres H_u, tres H_d y tres leptones) llevan la misma carga +1 de la fuerza izquierda. Un término de masa necesita +1 y −1. No hay ninguno con −1, así que no pesa ninguno.

Para los Higgs, que son bosones, otras masas valen. Para sus compañeras, los Higgsinos, no: dos de las tres parejas cargadas quedarían sin masa. LEP excluye esas partículas por debajo de 88 GeV. Un instantón del propio punto daría como mucho 10⁻⁸ GeV.

**Paso 5. La prueba en el mundo.** Si las familias se tratan distinto, un kaón puede volverse antikaón más deprisa de lo que se ve. Aquí lo hace el Higgs de la primera familia. Para respetar lo medido, tiene que pesar más de unos 2 × 10⁶ GeV. Con las fases sueltas, más de 4 × 10⁷.

- k = 0 con supercompañeras a 2,5 × 10⁶ GeV cae *justo en la raya*.
- k = 1 queda *excluido* por un factor de unos 500 000 a 2000 GeV, y unos 200 000 a 3000.

Pero el Higgs de 125 GeV pide lo contrario: supercompañeras a unos 10⁴ GeV. A 2,5 × 10⁶ saldría de unos 137 GeV.

**Paso 6. ¿Cabe en un espacio cerrado?** En el seis-dónut no. En otros sí hay sitio: se conocen espacios con 504 unidades de carga, y hasta 6664 en una clase menos sencilla. *La carga no cierra la idea.* Nadie me consta que haya puesto ahí un punto de orden 27.

**Veredicto.** Cuatro cosas piden escalas distintas: fuerzas, top, kaones y Higgs. Y falta una masa que el punto prohíbe. *Se aparta.*

*Regla que queda: el mismo 3 que hace tres familias de una sola mano hace también de una sola mano a los Higgs. Por eso no tienen masa propia.*

## 2. Las fuerzas, caso a caso (R17904, R17905)

S = 1/α_Y − 3/α₂ − (2/3)/α₃. Los cocientes 1 : 1 : 11/3 no cambian con k. *Symbolic* a un lazo, *numerical* a dos.

| k | entran | salen | comentario |
|---|---|---|---|
| 0, una escala | 3: m, M_s, X | 3 fuerzas | encaje, no predicción |
| 0, M_R aparte | 4 | 3 | m baja si M_R sube: 10⁵ y 1,5 × 10⁷; 2000 y 1,5 × 10⁸ GeV |
| 1, una escala | 3 | – | m = 5 × 10⁴ con 1/α derecha = −0,6: confina antes |
| 1, M_R aparte | 4 | 3 | dos lazos: m = 3000, 2000, 1000 GeV con M_R = 1,6, 2,4 y 4,7 × 10⁶ |
| 2 | 3 | – | la derecha no ayuda; m = 300 GeV |
| 3 | – | – | sin solución |

Con k = 1 no encuentro solución a 5000 GeV ni más arriba. Allí 1/α derecha en M_R es de 0,5 a 1: dos lazos solo orientan. *El borrador decía que m podía llegar a 2,4 × 10⁴ GeV; con 1/α positiva, a un lazo el tope es unos 1,5 × 10⁴.*

No he estudiado que las fuerzas derechas confinen. Los quarks derechos serían entonces compuestos, y la cuenta sería otra.

## 3. El top (R17906)

- Acoplo de partida y² = 2 g², con los tres vectores de solape 1/2, cada uno corriendo por separado. Por debajo de m, partículas conocidas a dos lazos con los valores de 1307.3536. *Numerical.*
- Supone tan β grande. Es lo que pide el punto: top y bottom salen con el mismo acoplo. Con tan β pequeña bajaría el top, pero el bottom pesaría casi igual.
- El mínimo hallado es 207 GeV, con k = 0, m = 2000 y M_R = 1,5 × 10⁸ GeV.
- La parte necesaria del Higgs, 0,47 en el caso de una escala, **sería un número elegido**. No veo razón en el punto. Las cargas de familia empujan a que sea 1.
- **Higgs.** A tan β grande y sin correcciones de las supercompañeras: 125 GeV con m = 10⁴, 137 GeV con m = 2,5 × 10⁶. Con esa m haría falta tan β = 2,2, incompatible con el punto anterior. La fuerza derecha puede sumar algo; empeora.

## 4. Por qué no pesa ningún Higgs (R17907, R17908)

| Campo | carga del U(1) izquierdo | color |
|---|---:|---|
| Q | −1 | sí |
| H (los tres pares) | +1 | no |
| L | +1 | no |

- H_u H_d tiene carga +2. H_u L también. Los únicos campos con −1 llevan color. A todo orden en perturbaciones no hay término de masa, ni con supersimetría rota. *Symbolic*, dado el contenido.
- El valor del neutrino derecho no ayuda: no tiene esa carga.
- **Consecuencia.** Solo mezclan con los winos los Higgsinos de los Higgs encendidos. Las dos parejas cargadas restantes quedan sin masa. Límite de ALEPH: 88 GeV (hep-ex/0203020).
- **Lo mismo prohíbe el término que enlaza los escalares H_u y H_d.** Si los dos se encienden, se rompe una simetría global y queda un axión de escala débil. *Argumento físico*, sin calcular.
- **Salida conocida:** un instantón de fuera del punto (hep-th/0609191). Los del punto dan como mucho M_s e^(−2πX/3): de 2 × 10⁻¹² a 2 × 10⁻⁸ GeV, y no he comprobado que tengan la carga justa. Para 100 GeV hace falta una acción de 23 a 25, *elegida*.
- Vale también para el punto de un tercio. Que falta el término lo dice ya 1304.0022.

## 5. El protón (R17909)

Límite de Super-Kamiokande, 2,4 × 10³⁴ años (2010.16098): unos 3 × 10⁻³² GeV⁻² para u u d e.

| Caso | Tamaño, GeV⁻² | ¿Pasa? |
|---|---:|---|
| k = 0, primera familia | 9 × 10⁻²² a 9 × 10⁻¹⁸ | no, por al menos 10 órdenes |
| k = 1, primera familia | 10⁻⁴⁴ a 10⁻⁴³ | sí |
| k = 1, segunda familia (c c s μ), cerrada con dos lazos débiles | 10⁻³² a 4 × 10⁻³¹ | en la raya |

El factor de delante no está calculado: tomo de 10⁻⁴ a 1 en la primera fila y 1 en las demás. *Heuristic*. En k = 0, subir la rotura de la primera familia por encima de 10⁹ GeV lo evita, con otro número elegido.

## 6. Kaones y mesones B (R17950 a R17952)

A primer orden la mezcla izquierda es casi nula, pero la **derecha no**: el punto da 0,03 a 0,04 entre d y s. Con ella, el intercambio del Higgs de la primera familia produce el operador C₄. Límites de UTfit (0707.0636): 3,6 × 10⁻¹⁵ GeV⁻² la parte real y 1,8 × 10⁻¹⁷ la imaginaria. *Numerical* con masas de quarks aproximadas.

| Caso | C₄ de kaones | Higgs de la familia 1, mínimo real / imaginario |
|---|---:|---|
| k = 0, m = 2,5 × 10⁶ | 4 × 10⁻¹⁵ | 2,6 × 10⁶ / 3,7 × 10⁷ GeV |
| k = 0, m = 10⁵ | 1,4 × 10⁻¹² | 2,0 × 10⁶ / 2,8 × 10⁷ |
| k = 1, m = 2000 | 2 × 10⁻⁹ | 1,5 × 10⁶ / 2,1 × 10⁷ |

- **El culpable es el Higgs, no la fuerza derecha.** El bosón neutro que distingue familias da 4 × 10⁻¹⁶, frente a 9,6 × 10⁻¹³ (real) y 4,4 × 10⁻¹⁵ (imaginaria): pasa. Con una mezcla derecha de 0,22 y fase grande no pasaría la imaginaria.
- **Mesones B:** k = 0 pasa de sobra; k = 1 falla por un factor 160 a 2000 GeV, y unos 70 a 3000 (reescalado).
- **¿Se puede medir?** Sí: a 2,5 × 10⁶ GeV los kaones ya están ahí. Aviso: la mezcla real de los quarks no sale del punto, así que lo que la arregle puede cambiar estos números. Tampoco he calculado la fase.

## 7. ¿Un espacio cerrado? (R17953)

1. Los 848 son para el seis-dónut con un giro de un tercio, donde caben 32: ahí es imposible.
2. En espacios de Calabi–Yau con orientifold se conocen hasta 504, y 6664 con siete-branas no locales (2204.13115). Con más formas, 1/g_s = 245 no obliga a 848.
3. No es imposible por carga. Falta un espacio con el punto, y no lo he buscado.

## 8. Veredicto y límites

| Prueba | k = 0 | k = 1 |
|---|---|---|
| Fuerzas | sí | sí, al borde de lo fuerte |
| Top menor de 200 GeV | no (207 a 261) | no (228 a 250) |
| Higgs de 125 | pide m ≈ 10⁴ | por debajo, con corrección de supercompañeras |
| Kaones | piden m ≥ 2 × 10⁶ | no |
| Protón | no, salvo escala elegida | en la raya |
| Masa de Higgsinos | prohibida en el punto | prohibida en el punto |

**Se aparta.** *El top solo podría arreglarse deformando el punto; la masa de los Higgsinos, con un instantón de fuera. Son dos elecciones, y ninguna quita el choque entre Higgs y kaones.*

Límites: una escala para todas las supercompañeras; sin correcciones en M_s ni en m; acoplos derechos fuertes en k = 1; no he movido los ocho campos que deforman el punto. No es una prueba contra las tres-branas en general: otros puntos, con los leptones y Higgs dentro de las hojas, no están mirados aquí.

## 9. Siguiente paso exacto

En esta construcción, ninguno. **Si se vuelve a las branas, la primera pregunta cuesta un minuto:** ¿hay dobletes con las dos cargas de la fuerza izquierda? Si todos llevan la misma, los Higgsinos no pesan. La plaza 3 puede usar la misma pregunta como criba de cualquier modelo de cuerdas abiertas.

## 10. Registros propuestos (en inglés)

- R17904 *At the Delta(27) point each family whose right-handed force is broken at the string adds 6 to the slope of the sum rule: -12, -6, 0, 6* (symbolic, one loop)
- R17905 *With one such family the forces meet only with superpartners at about 3 TeV or below and nearly strong right-handed forces* (numerical, two loops)
- R17906 *The top stays between 207 and 261 GeV in every case computed when the light Higgs belongs to the third family* (numerical)
- R17907 *At the Z3 and Delta(27) points all colourless weak doublets carry the same U(1) charge, so no Higgsino mass exists at any order in perturbation theory* (symbolic, given the content)
- R17908 *Instantons of the small nodes at the point give at most 2e-8 GeV to that mass* (heuristic)
- R17909 *With all right-handed forces broken at 2.5e6 GeV the first-family instanton exceeds the proton bound by at least ten orders* (heuristic)
- R17950 *Kaon mixing asks the first-family Higgs to weigh more than about 2e6 GeV, or 4e7 with a phase of order one* (numerical, approximate quark masses)
- R17951 *That excludes the case with one broken family and leaves the one-scale case at the bound* (numerical)
- R17952 *Family-dependent right-handed bosons at 2.5e6 GeV pass the kaon bounds with the mixing of the point* (numerical)
- R17953 *The three-brane charge does not forbid a compact space in general: 504 and 6664 units are known, 32 on the six-torus* (literature)
- R17954 *At large tan beta the Higgs mass asks superpartners near 1e4 GeV and 2.5e6 GeV gives about 137 GeV* (numerical, no superpartner corrections)
- R17955 *The Delta(27) three-brane construction is set aside: top, kaons, Higgs mass and Higgsino mass disagree* (heuristic, verdict)

Libres: R17956 a R17959.

## 11. Referencias abiertas

- UTfit, 0707.0636 (tabla de límites). ALEPH, hep-ex/0203020 (resumen). Super-Kamiokande, 2010.16098 (resumen).
- D. Buttazzo y otros, 1307.3536 (valores de partida). Las ecuaciones de dos lazos están escritas de memoria; con ellas λ(10⁴ GeV) = 0,067.
- C. Crinò, F. Quevedo, A. Schachner, R. Valandro, 2204.13115 (resumen y tabla 1).
- R. Blumenhagen, M. Cvetič, T. Weigand, hep-th/0609191 (introducción).
- M. Cicoli y otros, 1304.0022 (sección 3.3).
