**Decisión en 4D que cambia: «poco» se parte en dos. Para la frase de las 4 dimensiones basta algo más débil que «floja a toda distancia». Para la prueba de la balanza, el tope de tamaños y los peldaños separados sigue haciendo falta más, y eso sigue impuesto.**

# core-weakall: ¿qué tiene que querer decir «interactúa poco»?

> **Nota del 30 de diciembre de 2026, integración 81.** Registrado como R13240 a R13249; un autor, argumentos a mano. Repetido al integrar, con la misma salida; la suma sobre las 240 raíces de E8 se ha rehecho con otro código. No hay prueba de que la frase aguante con cualquier cuerda fuerte: solo dos casos conocidos, y descansan en dualidades, que son conjeturas.

## Una página para el propietario

**La frase no cambia.** Solo pregunto qué debe significar «interactúa poco», y si eso se ve, se deduce o se pone a mano.

**Paso 1. Hay dos «poco».**

- *Por fuera:* nuestras fuerzas son flojas. Eso se mide hasta los aceleradores y, si nada raro hay en medio, sigue siendo así hasta la cuerda.
- *Por dentro:* la cuerda también es floja en las direcciones escondidas. Eso no lo ha medido nadie.

La diferencia es una cuenta de copias. Cada fuerza tiene copias pesadas que se mueven por dentro: **intensidad por dentro ≈ intensidad por fuera × número de copias.** Con 1/25 por fuera bastan unas pocas decenas de copias para que dentro sea fuerte.

**Paso 2. ¿Necesita la frase que sea floja por dentro? No he encontrado ningún caso.** El único sitio delicado es quitar las 8 dimensiones. He hecho fuerte la cuerda de las dos maneras conocidas:

| Cuerda | Qué pasa al hacerse fuerte | ¿Entra nuestro quark en 8? |
|---|---|---|
| E8 × E8 | se abre una dirección más: 10 + 1 = 11 | no: por cada quark zurdo sale otro que lo cancela |
| SO(32) | se convierte en una cuerda abierta | no: sigue habiendo un solo campo que paga |

Los ejemplos que sí meten el quark en 8 son de *otra* cuerda abierta, y esa es floja. Los quita la palabra «cerrada», no la palabra «poco».

**Paso 3. ¿Dónde sí hace falta?** En lo que añadimos después de la frase: la prueba de la balanza, el tope de unas cien longitudes de cuerda y parte de los peldaños separados.

**Paso 4. ¿Hay algo medido que obligue a que sea floja por dentro? No.** Probé la intensidad de las fuerzas, la gravedad, la balanza y el protón. Hay una descripción conocida, con la cuerda fuerte, que encaja con las mismas fuerzas flojas por fuera.

**Lo que queda.**

| Para | Basta con que «poco» signifique | ¿Qué es? |
|---|---|---|
| la frase, 4 dimensiones | la cuerda no pasa de 11, y un solo campo paga las sumas del color y de la débil | deducido si es floja; comprobado en los dos casos fuertes conocidos con interior liso; lo demás, sin demostrar |
| la balanza y los tamaños | floja también por dentro | **impuesto** |

**Lo primero que falla.** Un interior sin forma geométrica *y* con la cuerda fuerte: ahí nadie sabe contar los campos que pagan.

**Una advertencia.** «Cerrada» solo tiene sentido claro cuando la cuerda es floja: la misma SO(32) es cerrada vista floja y abierta vista fuerte. *Las dos palabras impuestas no son independientes.*

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13240 a R13249, solo propuestas. Rama `opus-5.5-high/core-weakall`. Un autor, sin revisar. Programa: [core_weakall.py](../scripts/core_weakall.py), unos segundos, 12 comprobaciones exactas y cuatro órdenes de magnitud; salida en [core_weakall.txt](../data/core_weakall.txt). Sin cuerdas nuevas ni barridos. Física conocida puesta en orden; no reclamo novedad.

**Símbolos.** α: intensidad de una fuerza en 4D, a la escala de la cuerda. g: intensidad de la cuerda en 10 dimensiones. v: volumen interior en celdas (2π)⁶ α′³. «Pagador»: campo de dos índices que cancela una suma de cargas. u = tr C² y t = tr C³ para el color; w = tr W² para la débil; p₁: curvatura.

## 1. Qué necesita cada paso

«4D»: basta que las fuerzas sean flojas por fuera. «10D»: hace falta g pequeña. «Nada»: la intensidad no entra.

| Paso | Qué necesita | Por qué | Si se quita |
|---|---|---|---|
| 26 y 10 como números de la superficie | que exista *un* régimen flojo, no que estemos en él | son cuentas de la superficie de la cuerda | sin régimen flojo no hay superficie de la que hablar |
| D ≤ 10 | g finita, y que al bajar g hasta 0 no cambie el número de direcciones sin fin | con g finita la undécima dirección es un segmento finito | en el límite g infinita, D = 11: impar, sin mano. **Inofensivo.** Hace falta *no llegar a 12* (R13082) |
| D impar | nada | no hay mano | – |
| D = 2, 6, 10 | nada | CPT | – |
| D = 8, las sumas | nada | el número neto de quarks es entero | – |
| D = 8, la lista de pagadores | la condición de la sección 2 | ver allí | dos o más pagadores sin orientifold: R13085, *a cuerda floja* |
| D = 4 | nada | 2 − 1 − 1 = 0 | – |
| Quark fuera del lado con compañeros (R11000) | 10D | habla de estados perturbativos | en cuerda abierta o fuerte no se aplica |
| Peldaños separados (R13141, R13225) | número *finito* de copias por debajo de la cuerda; menos que «10D» | con infinitas, la primera corrección es infinita | tubo sin fin |
| Producto «espacio × interior» (R13149) | 10D | la prueba es a primer orden y sin fuentes | en la E8 × E8 fuerte los dos bordes *son* fuentes: ecuación (2.3) de [hep-th/9602070](https://arxiv.org/abs/hep-th/9602070) |
| Tope de unas 100 longitudes (R12542) | 10D | v = g²/α | v crece como g² |
| Masa de la cuerda, 6·10¹⁷ a 4·10¹⁸ GeV | 10D | G = α α′/8 es a nivel árbol | en 11 dimensiones G y α dejan de ir juntas |
| Prueba de la balanza (R13181, R13223) | 10D | necesita todas las fuerzas como estados perturbativos | la undécima dirección solo la siente la gravedad |

**Cuenta.** La frase se apoya en las siete primeras filas: cuatro no miran la intensidad y tres piden algo menor que «floja por dentro». Las otras seis son apoyos o consecuencias.

## 2. La palabra mínima en D = 8

**La condición exacta** (*simbólica*). En D = 8 cada pagador i aporta (k₃ⁱ u + k₂ⁱ w − κⁱ p₁) × (aⁱ t + …). Con color equilibrado y solo quarks y antiquarks:

1. No hay término t·u: Σ aⁱ k₃ⁱ = 0.
2. No hay término t·p₁: Σ aⁱ κⁱ = 0.
3. El quark que buscamos necesita t·w: Σ aⁱ k₂ⁱ ≠ 0.

Las tres caben a la vez **si y solo si** la lista k₂ *no* es combinación de las listas k₃ y κ. Luego lo mínimo es:

> *Lo que paga la suma de la débil lo pagan también el color o la curvatura, en proporciones fijas.*

«Un solo pagador que sienta el color *o* la curvatura» basta. Para las sumas, «floja» no entra.

| Pagadores | ¿Cabe el quark en D = 8? |
|---|---|
| uno, y siente el color | no |
| uno, y siente solo la curvatura | no |
| uno que no siente ninguna de las dos | sí |
| dos, tres pilas de hojas con carga total cero (R13085) | **sí** |
| dos, con color y débil en igual proporción | no |

*Mejora de `core-review2`:* la curvatura no sobra. Con k₃ > 0 basta el color; si alguien baja k₃ a 0, el término t·p₁ sigue cerrando la puerta.

## 3. D = 8 con la cuerda fuerte

**E8 × E8** (*simbólico; el programa lo comprueba con fracciones exactas*). [Hořava y Witten](https://arxiv.org/abs/hep-th/9510209) (resumen): dos bordes de 10 dimensiones con un E8 en cada uno.

1. Cada borde lleva los fermiones de su E8. En D = 8 su interior son dos direcciones, con cualquier campo encendido.
2. El número neto de cada pieza es Σ (α·Q)(α·x)ⁿ sobre las 240 raíces. Q es el campo interior y x nuestras cargas.
3. E8 no tiene cantidades propias de grado 3, 4, 5, 6 o 7 que no sean potencias de la de grado 2. Por eso Σ (α·Q)(α·x)⁵ = 30 (x·x)² (x·Q).
4. Q deja vivos el color y la débil, luego es perpendicular a ellos: x·Q = 0. **Todo da cero:** ni quarks netos ni tripletes netos.

No usa la intensidad, *ni siquiera cuántos pagadores hay*. Tampoco importa que el interior tenga más bordes, porque cada uno da cero por su cuenta.

**SO(32)** (*simbólico; dualidad conocida*). Su versión fuerte es la tipo I, [hep-th/9510169](https://arxiv.org/abs/hep-th/9510169).

1. Es abierta, pero *con el espejo que hace la cuerda no orientada*. Ese espejo quita el segundo pagador y deja uno.
2. Una pila de color con flujo m da un índice de color de 24 m y 2 m quarks (3,2). Doce por doblete, como en R12522.
3. Color equilibrado pide m = 0. Entonces no queda ningún quark. Es la misma cuenta que R13007: las sumas no saben si la cuerda es fuerte.

**Un tercer camino que no llega a D = 8** (*conocido, más una cuenta de tamaños*). El instantón pequeño, que en D = 6 trae otro pagador ([hep-th/9603003](https://arxiv.org/abs/hep-th/9603003), resumen), ocupa *cuatro* direcciones internas. En D = 8 solo hay dos, tres si la cuerda es fuerte. No cabe. Y en D = 6 no estorba: el 6 cae por CPT sin usar la cuerda.

**¿Y la cuenta 8 − 6 = 2?** Con la undécima dirección abierta es 9 − 7 = 2, o 11 − 7 = 4. El 4 no cambia: se añade una dirección y se esconde una más. *La cuenta de energías 1/24, 1/48… sigue siendo de la cuerda floja:* no sé escribirla en 11.

**Lo que no cubro.** Interiores sin geometría a cuerda fuerte; cuerdas cerradas sin supersimetría cuya versión fuerte no se conoce, salvo cuando el interior es liso y a intensidad finita, porque ahí la suma viene de las 10 dimensiones; los sextetes, que ya excluye H6.

## 4. ¿Se puede deducir «floja por dentro» de algo observado?

**La relación** (*orden de magnitud*). De 1/α = v/g² (R12541) y del número de copias por debajo de la masa de la cuerda en un interior liso, N ≈ (π³/6) v ≈ 5,2 v:

> **α × N ≈ 5,2 g².**

Con 1/α = 25 y g = 1 son unas 130 copias; de 12 a 50, entre 60 y 260. «Floja a toda distancia» y «floja en 4D *contando las copias*» son lo mismo. Observamos α; nadie ha contado N.

| Hecho | ¿Excluye g grande? | Por qué |
|---|---|---|
| α medida, de 12 a 50 a la escala de la cuerda | no | en 11 dimensiones α = (4πκ²)^(2/3)/(2V): basta V grande |
| G medida | no | allí el tamaño ρ de la undécima dirección la ajusta |
| Balanza, 30 µm | no | si las fuerzas se unen a 2·10¹⁶ GeV, 1/ρ ≈ 5·10¹⁵ GeV: 10²⁶ veces por debajo de su alcance |
| Protón | solo con hipótesis | un interior de 2·10⁷ GeV lo desintegraría enseguida *si nada lo prohíbe*; con una regla que lo prohíba, no dice nada |
| Fuerzas unidas a 2·10¹⁶ GeV | **más bien al revés** | con esa hipótesis, Witten da G unas 400 veces demasiado grande si la cuerda es floja, y mejor si es fuerte |

**Veredicto: no hay ninguno.** La última fila depende de creer en esa unión. No usamos esa hipótesis, así que tampoco cuenta en contra.

## 5. Los contraejemplos si se quita «por dentro»

**A la prueba de la balanza.** [Schwarz, 2403.12899](https://arxiv.org/abs/2403.12899), abierto entero, propone que la dimensión oscura de micras sea *la undécima de E8 × E8*: solo la siente la gravedad, y nuestras fuerzas viven en un borde. Con las fórmulas (1.13) de Witten y 1/α = 25:

| | Tamaño del interior de seis | Undécima dirección |
|---|---:|---:|
| fuerzas unidas a 2·10¹⁶ GeV | 2·10¹⁶ GeV | 5·10¹⁵ GeV |
| 30 µm de radio | **2·10⁷ GeV** | 7·10⁻³ eV |

*Freno.* Si los dos bordes llevan flujos distintos, el segundo E8 se hace fuerte antes: a primer orden pide un interior por encima de unos 4·10¹⁶ GeV, y las micras no caben. Hacen falta dos mitades iguales, o un interior muy desigual. Es una posibilidad, no un vacío.

**Consecuencia.** Ver esa dimensión tumbaría «floja por dentro», *no* la frase de las 4 dimensiones: nuestros quarks seguirían en 4.

**Al tope de tamaños.** El mismo ejemplo.

**A la frase.** No tengo ninguno. No es una prueba de que no exista.

## 6. Las dos palabras no son independientes

- Decir «los quarks son vibraciones de una cuerda *cerrada*» supone que hay vibraciones contables, es decir, cuerda floja.
- La misma teoría SO(32) es cerrada con g pequeña y abierta con g grande.
- Schwarz lo escribe sin rodeos: con intensidad fuerte, la teoría E8 × E8 «no es una teoría de cuerdas».

Por eso «cerrada», leída como H3, ya arrastra «floja por dentro». Quien quiera una ley que valga también con cuerda fuerte tiene que decirla sin «cerrada», con la condición de la sección 2. *Lectura mía, no un teorema.*

## 7. Correcciones

- **Al encargo, punto 3a:** la versión fuerte de SO(32) *no* es el caso de R13085. R13085 y R12784 usan hojas sin el espejo, con dos pagadores. Con el espejo queda uno y D = 8 sigue cerrado.
- **`core-hyp`, sección 4 y R13150:** sus dos ejemplos valen para «una dirección escondida», pero ninguno abre D = 8. El instantón pequeño no cabe allí. Su tabla, «sin *poco* puede aparecer un segundo campo que paga», debe añadir «no en D = 8, que sepamos».
- **`core-hyp`, sección 4:** «no gano una palabra» era cierto para la ley entera. Para la frase sola, sí se gana.
- **`core-review2`, sección 5:** la gravedad no sobra si no se quiere usar k₃ > 0.
- **`core-review3` y R13223:** una escalera de micras tumba «cerrada y poco» *leídas como cuerda floja por dentro*. Conviene añadir que la frase de las 4 dimensiones sobreviviría.
- **H2:** «vale el primer orden» se puede cambiar, solo para la frase, por la condición de la sección 2.

## 8. Límites

1. La dualidad fuerte de SO(32) y la de E8 × E8 son conjeturas muy comprobadas, no teoremas. Sin supersimetría, como pide el quark en D = 8, se comprueban menos.
2. «El espejo deja un pagador» es conocido; lo he aplicado a mano. El programa comprueba la cuenta de cargas, no el espectro de la cuerda.
3. D ≤ 11 con g finita supone que se puede bajar g sin que cambie el número de direcciones sin fin.
4. Los números de 11 dimensiones son a primer orden, para un interior de tamaño parecido en todas direcciones.
5. Abiertos: 2403.12899 entero y las secciones 1 y 2 de hep-th/9602070. De los demás, solo el resumen.
6. **Ejecutado:** `core_weakall.py` entero (12 de 12) y `ruff` sobre él. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13240 | 'Weak' splits in two: the sentence that gives D = 4 needs only that D never reaches 12 and that the payers of the weak sum are paid by colour or curvature too; the balance test, the size ceiling and the product form need a weak ten-dimensional string, which stays imposed | verdict; uses R13241 to R13247; amends R13140 |
| R13241 | In D = 8 a quark doublet with balanced colour fits the sums if and only if the list of weak levels is not a combination of the lists of colour levels and curvature coefficients of the two-forms; one two-form felt by colour or by curvature closes D = 8 at any strength | symbolic, exact check of small cases; sharpens R13084, R13086 |
| R13242 | With E8 gauge fields on a smooth two-dimensional interior the net number of quark doublets and of colour triplets in D = 8 is zero at any coupling and for any number of walls, because E8 has no invariants of degree 3 to 7 other than powers of the quadratic one | symbolic, exact |
| R13243 | The strong form of the SO(32) string, type I, keeps one two-form in D = 8: net colour index 24 m and 2 m quark doublets, so balanced colour leaves none; the several payers of R12784 and R13085 belong to oriented open strings | symbolic for the count; the duality is literature (hep-th/9510169) |
| R13244 | A small instanton cannot add a payer in D = 8: it fills four inner directions and the interior has two, or three at strong coupling | known physics, by hand; restricts R13150 |
| R13245 | Strength outside times the number of gluon copies below the string mass is about 5.2 g_s^2: 'weak at every distance' is 'weak in 4D counting the copies', and the copies are not observed | order of magnitude; smooth interior; uses R12541 |
| R13246 | No measured fact tried (forces, gravity, 30 micrometres, proton) excludes a strong ten-dimensional string; if the forces meet at 2e16 GeV the strong one fits Newton's constant better | verdict; hep-th/9602070 |
| R13247 | COUNTEREXAMPLE to the balance test without 'weak inside': the eleventh direction of E8 x E8 felt by gravity alone; 30 micrometres ask an interior of about 2e7 GeV at 1/alpha = 25 and equal fluxes on both walls | literature, 2403.12899, hep-th/9602070; numbers at leading order |
| R13248 | 'Closed' and 'weak' are not independent: the same SO(32) theory is closed at weak coupling and open at strong coupling | reading; hep-th/9510169 |
| R13249 | OPEN: a non-geometric interior at strong coupling, where the number of two-forms in D = 8 is not known | open |

R13250 a R13259 quedan libres.

**Mapa.** Ley, paso 3: *vivo*; «poco» recortada para la frase, impuesta para las pruebas. Ninguna cuerda cambia de estado.

## 10. Siguiente paso

Una sola pregunta para otro modelo: ¿hay un mundo de 8 dimensiones, con cuerda fuerte e interior sin geometría, que tenga un segundo campo de dos índices? Si no lo hay, la frase se sostiene sin la palabra «poco».
