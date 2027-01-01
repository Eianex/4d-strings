1. **Qué se ha construido.** La segunda bajada de la cuerda 15:2. He calculado las masas exactas de los campos que tenían que romper SU(4), y he dejado rodar la cuerda en el tiempo con todos sus campos.
2. **Qué cambia.** **15:2 no pasa a cuerda base.** Su Higgs se enciende casi a la vez que los neutros, a la escala de la cuerda (entre 0,06 y 0,17 veces M_s). Lo que debía romper SU(4) no se enciende nunca: se aleja al caer. 19:5 y 13:4 tampoco sirven: en 19:5 lo más inestable es un campo con color; en 13:4 todo apunta a que cae la fuerza débil.
3. **Nuevo:** en las tres cuerdas, la primera caída deja sin tocar las masas de nuestros campos inestables (K = 0 exacto). Y en 15:2 hay un producto de cuarto orden que separa el bottom del top y del tau. **Comprobación:** las cinco condiciones se subieron antes de calcular; fallan la 1 y la 3, por signo.

# build-fallen: la cuerda 15:2 después de su primera caída

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18700 a R18709, solo propuestas. Un autor, sin lector. Datos: `data/build_fallen.txt`. Código: `scripts/build_fallen.py`. *La sección A se subió antes de calcular y no se ha tocado.*

## Para el propietario, por pasos

**Paso 1. De dónde venimos.** 15:2 era la cuerda que caía sola sin romper nuestras fuerzas. Le quedaba SU(4), una fuerza mayor que contiene al color. El color real es SU(3). Faltaba que la propia cuerda diera el paso SU(4) → SU(3).

**Paso 2. Quién puede darlo.** Un campo puede encenderse solo si su masa² es negativa. Es como una bola en lo alto de una colina: rueda. En 15:2 solo cuatro campos pueden romper SU(4). Su masa² exacta es +0,014. Están en el fondo de un valle. *No ruedan.*

**Paso 3. ¿Los arrastra la caída?** Cuando unos campos se encienden, cambian la masa de los demás. Aquí la de esos cuatro sube:

- caída 0: +0,014
- caída 0,1: +0,024
- caída 0,2: +0,034
- caída 0,4: +0,054

Cuanto más cae la cuerda, más lejos queda el color SU(3).

**Paso 4. El Higgs.** Su masa² es −0,10 al empezar. Y sigue en −0,10 por mucho que caigan los cuatro primeros neutros. No hay ningún producto que los una, así que no lo notan. El Higgs rueda casi tan deprisa como ellos: su masa² es −0,10 y la de ellos −0,12.

**Paso 5. Qué significa.** El Higgs se encendería a la escala de la cuerda. El W y el Z pesarían casi como la cuerda, del orden de 10¹⁴ veces más de lo que se mide. Esa no es nuestra física.

**Paso 6. Lo que sí sale bien.** En 15:2 existe un producto de cuatro campos que une el quark d derecho con una partícula pesada nueva. No lo hace con el quark u ni con el electrón. Por eso bajaría el bottom y dejaría quietos el top y el tau. Es la dirección que piden los datos. Pero necesita encendido justo el campo que no se enciende.

**Paso 7. Las otras dos.** En 19:5, el campo más inestable de los exactos lleva color: caería el color. En 13:4, el grupo que baja primero contiene un Higgs: caería la fuerza débil.

**Paso 8. Lo que aprendemos.** Dejar caer la cuerda no arregla un Higgs inestable. Solo lo arregla si el Higgs está en un producto con lo que cae. Es una pregunta que se contesta a mano, antes de calcular ninguna masa.

## 1. Veredicto contra las cinco condiciones

| Condición | 15:2 | Por qué | Etiqueta |
|---|---|---|---|
| 1. El color llega a SU(3) | **no** | rompedores a +0,0144 (malla doble: +0,0129), y K positivo en la caída | `numerical` en el origen; `numerical` a cuarto orden en la caída |
| 2. Con una columna | **no hay freno a tercer orden** | dos columnas cuestan 0,25; una cuesta 0,50 | `symbolic` |
| 3. El Higgs no va antes | **no** | −0,1018 (malla doble: −0,1036) y K = 0 | `numerical` + `symbolic` |
| 4. La caída para antes de 0,42 | **no, a cuarto orden** | la energía sigue bajando en x = 0,8 | `numerical` |
| 5. Algo separa bottom de top y tau | **sí, permitido a cuarto orden** | F_R · sexteto · rompedor · neutro | `symbolic` (la regla lo permite; su tamaño no está calculado) |

La apuesta A5 era que fallaba la 1. Falla, y también la 3, que es peor: *la 1 deja una fuerza de más, la 3 destruye una que se mide.*

## 2. A mano: los cuatro precios de 15:2

Masas² en g² M_s². K es cuánto sube la masa² por unidad de x.

**(a) SU(4) → SU(3).**

- Los cuatro neutros son dos tablas (4,1,2) y sus conjugadas: llevan SU(4) **y** la fuerza derecha. Rompen las dos a la vez, SU(4) × SU(2)_R → SU(3) × U(1)_Y. No tocan la izquierda, ni SU(8), ni la otra SU(4). Van en pareja de carga opuesta, así que el grupo de carga cero existe. `symbolic`
- El freno de la segunda columna es el producto rompedor · rompedor · sexteto. Necesita un *escalar* sexteto de color. 15:2 no tiene ninguno. *El mismo hecho que protege el color le quita el freno.* `symbolic`
- Sin freno, la segunda columna sale gratis: para la pareja, 0,25 contra 0,50. El color acabaría en SU(2). `symbolic`
- Hay una cadena que sí los bajaría: neutros → X → rompedor, con K = −0,29 y −0,33. X son 64 estados neutros de la división. No le da tiempo (sección 4). `symbolic`

**(b) Bottom, top y tau.**

- A tercer orden: ningún producto F_R · sexteto · escalar. Los tres siguen iguales. `symbolic`
- A cuarto orden: F_R · sexteto · rompedor · neutro, **permitido** por todas las cargas y por las reglas del lado derecho. Hay 480 combinaciones con X y 84 con neutros ordinarios. Con F_L: ninguna, porque haría falta un campo con fuerza débil. `symbolic`
- Un sexteto de SU(4) contiene un d y su opuesto. No contiene u ni electrón. El producto solo mezcla el d derecho. El bottom baja; top y tau no, a este orden. `symbolic`

**(c) Los 28 pares d.** 26 son sextetos de SU(4) y 2 son parejas derechas. El primer grupo da masa a 8 sextetos y deja 18 ligeros. Con *todos* los neutros ordinarios encendidos quedan 4 ligeros. Esos cuatro no reciben masa a tercer orden. `symbolic`, con coeficientes al azar para el rango.

**(d) Ningún escalar ordinario con color.** No prohíbe ninguna masa de quark: el Higgs es un escalar sin color. Prohíbe dos cosas: el freno de las columnas y un rompedor ordinario. Por eso el color solo puede bajar con los escalares de la división. `symbolic`

Ningún precio cierra la puerta a mano él solo. Por eso seguí con el paso 2.

## 3. Masas a lo largo de la primera caída

Encendidos los cuatro neutros del primer grupo, a partes iguales:

| Campo | x = 0 | 0,05 | 0,1 | 0,2 | 0,4 |
|---|---|---|---|---|---|
| Higgs más bajo | −0,1018 | −0,1018 | −0,1018 | −0,1018 | −0,1018 |
| Rompedores, tabla 1 | +0,0144 | +0,0194 | +0,0244 | +0,0344 | +0,0544 |
| Rompedores, tabla 2 | +0,0144 | +0,0219 | +0,0294 | +0,0444 | +0,0744 |
| Escalar cargado del sector oculto | +0,0400 | +0,0400 | +0,0400 | +0,0400 | +0,0400 |
| X más bajo | +0,0292 | +0,0147 | +0,0002 | −0,0287 | −0,0866 |

**El signo sale a mano.** Para un campo ordinario y un grupo de carga cero, la energía de la fuerza se anula. Queda K = suma de los productos de tres. Un producto solo puede sumar. Si no hay producto, K = 0. Para el Higgs no lo hay. `symbolic`

**Error.** El origen está integrado en dos mallas, 5100 y 7500 puntos:

| Campo | Malla 1 | Malla 2 |
|---|---|---|
| Neutro | −0,1206 | −0,1224 |
| Higgs | −0,1018 | −0,1036 |
| Rompedor | +0,0144 | +0,0129 |

El cambio es 0,002, cuatro veces más que el 0,0005 que puse en las condiciones. Los signos aguantan: la masa² más pequeña de las tres es 7 veces ese cambio. Con x ≠ 0 *no* he integrado: el fondo encendido no es una cuerda libre. Solo está la parte de árbol. Estimo el cambio del lazo en 0,01 como mucho a x = 0,1, diez veces menos que el Higgs. `heuristic`

## 4. Orden de los hechos

Dejo bajar la cuerda por la máxima pendiente, a cuarto orden, desde cuatro empujones al azar con φ² de 10⁻⁴ por campo. Σφ² se reparte así:

| x total | Neutros ordinarios | Higgs | Rompedores | X |
|---|---|---|---|---|
| 0,05 | 0,033 a 0,038 | 0,011 a 0,016 | menos de 0,0005 | 0,001 |
| 0,1 | 0,071 a 0,081 | 0,020 a 0,030 | menos de 0,0003 | 0,001 |
| 0,2 | 0,154 a 0,171 | 0,033 a 0,050 | menos de 0,0002 | 0,001 |
| 0,4 | 0,337 a 0,363 | 0,043 a 0,066 | 0 | 0,001 a 0,002 |
| 0,8 | 0,719 a 0,761 | 0,047 a 0,083 | 0 | 0,001 a 0,008 |

1. **Lo segundo que se enciende es el Higgs, y en realidad va a la vez.** Sus masas² son −0,10 y −0,12. Tamaño: entre 0,10 y 0,17 M_s para x entre 0,05 y 0,1. Con empujones de 10⁻⁸ (dos pruebas) el Higgs va más retrasado, entre 0,06 y 0,10 M_s, pero se enciende también. *El tamaño depende del empujón; que se encienda, no.* `numerical` a cuarto orden.
2. **Los rompedores se apagan.** Su masa² al final es +0,14.
3. **Con el Higgs sujeto a cero a mano** (tres empujones), los rompedores tampoco se encienden hasta x = 0,8. X sí se vuelve inestable, a partir de x ≈ 0,1, pero va muy retrasado. La cadena de (a) queda fuera de donde vale el cálculo. `numerical`
4. **La caída no para** a cuarto orden. El producto de los cuatro neutros está permitido y daría un freno en x ≈ 0,8/λ, con λ sin calcular. Pararía antes de 0,42 solo si λ pasa de 1,9. *No salva al Higgs*, que cae igual. `heuristic`

## 5. 19:5 y 13:4

Masas exactas de los neutros más bajos. Añadí un campo por cuerda que no es neutro, porque decide:

| Cuerda | Campo | Regla | Exacta |
|---|---|---|---|
| 19:5 | neutros | −0,0774 · −0,0704 | −0,0632 · −0,0627 |
| 19:5 | **sexteto con color** | −0,0591 | **−0,0867** |
| 13:4 | neutros | −0,0858 · −0,0732 | −0,1212 · −0,0447 |
| 13:4 | rompedor (4,2) ordinario | −0,0239 | −0,0263 |

**Corrección.** Yo decía que la regla pone los neutros entre 0,035 y 0,050 demasiado altos. *No es general.* En 15:2 sí (0,036). En 19:5 los pone demasiado bajos (0,008 y 0,014). En 13:4 hay uno de cada. La regla no sirve para corregir con un número fijo. `numerical`

**19:5, cerrada.**

- (a) Rompedores: de la división, a +0,024 con la regla. Aquí sí hay sextetos escalares, pero ese es el problema.
- El sexteto de color es lo más inestable de lo calculado exacto, y K = 0 a lo largo de los neutros: la caída no lo protege. Un sexteto de SU(4) es un triplete de color y su opuesto. Encenderlo rompe SU(3). `numerical` + `symbolic`
- (b) El producto F_R · sexteto · rompedor existe ya a **tercer** orden, para los F_R de un solo sector. Mejor que 15:2, pero no sirve de nada sin color.
- (c) Los 13 sextetos siguen sin masa tras el primer grupo (el de la regla). Con todos los neutros ordinarios encendidos la reciben los 13.
- (d) Tiene escalares ordinarios con color: siete sextetos, dos de ellos a −0,087.

**13:4, cerrada con la regla.**

- (a) Es la única de las tres con rompedor ordinario inestable, (4,2) a −0,026 exacta.
- (b) F_R · sexteto · rompedor existe a tercer orden.
- (c) Cinco sextetos. Con todos los neutros ordinarios encendidos queda uno sin masa.
- (d) Tiene escalares con color, también con fuerza débil.
- Su primer grupo, −0,0186, son seis campos, y dos son un Higgs (2,2): rompe la fuerza débil. El mejor grupo sin Higgs ni color está en −0,0169. La diferencia es 0,0017, *menor que el error de la regla*: qué cae primero no es firme. Pero ese otro grupo tampoco toca SU(4), y deja al rompedor con K = 0. `heuristic`

## 6. Lo que es común: la caída no toca lo nuestro

Por el primer grupo neutro, K vale cero **exacto** para nuestros campos ordinarios inestables:

- 15:2: los cuatro Higgs negativos.
- 19:5: los tres sextetos de color y los cinco Higgs negativos.
- 13:4: las tres tablas con color negativas (con el grupo que no toca color ni débil).

*La caída no es un escudo.* Un Higgs con masa² negativa en el origen sigue negativo, salvo que tenga un producto de tres con los campos que caen. La pregunta correcta para la próxima cuerda no es «¿cae sin romper nada?». Es «¿tiene el Higgs un producto con lo que cae?». `symbolic` en las tres; no lo afirmo para otras.

## 7. Cuántas cuerdas

- En la lista hay 444 cuerdas de dos operaciones.
- 164 tienen cerradura en SU(8). De ellas he mirado 108 en la entrega anterior.
- Las otras 336 son 56 con cerradura, sin mirar, y 280 sin ella. No las he corrido.
- En esta entrega: 3 de las 108, elegidas por conservar la carga al caer.

Elegido: las tres cuerdas, dónde están nuestras fuerzas y los empujones iniciales. Reproducido: nada medido. No se usa el recuento de 22 de 56: es el del azar.

## 8. Límites

- Con x ≠ 0 las masas son de árbol, sobre el lazo en el origen.
- Los escalares de la división van solo con sus tamaños, sin fases. Más fases pueden bajar la energía de los rompedores; no cambian su masa² de +0,014 en el origen.
- Cada caída es un camino de máxima pendiente, no el movimiento real ni un vacío. No hay vacío final.
- Los productos de cuarto orden están permitidos. Sus coeficientes no están calculados.
- Parte de las masas se copian entre tablas con las mismas etiquetas.
- 19:5 y 13:4 mezclan masas exactas y de la regla.

## 9. Títulos propuestos

- **R18700** · En 15:2, lo que rompe SU(4) a SU(3) tiene masa² +0,014 y sube al caer la cuerda. `numerical`
- **R18701** · En 15:2 el Higgs conserva masa² −0,10 a lo largo de la primera caída (K = 0) y se enciende a la escala de la cuerda. `numerical`
- **R18702** · En 15:2 dos columnas ganan a una, y falta el sexteto escalar que lo frenaría. `symbolic`
- **R18703** · En 15:2 el producto F_R · sexteto · rompedor · neutro está permitido a cuarto orden, y su gemelo con F_L no. `symbolic`
- **R18704** · En 19:5 un sexteto de color es más inestable (−0,087) que los neutros más bajos integrados (−0,063). `numerical`
- **R18705** · En 15:2, 19:5 y 13:4 el primer grupo neutro no da masa a nuestros campos ordinarios inestables. `symbolic`
- **R18706** · La regla de signos no tiene un desvío fijo en los neutros: de −0,036 a +0,029. `numerical`
- R18707 a R18709 quedan libres.

## 10. Siguiente paso exacto

Leer, sin integrales, la tabla de productos del Higgs en las cuerdas ya abiertas: ¿hay un producto neutro · Higgs · Higgs′ con un neutro de los que caen? Solo una cuerda con ese producto puede dejar el Higgs ligero después de caer. Si ninguna lo tiene, la caída libre no lleva a nuestro universo desde esta lista, y conviene construir el vacío sin masas² negativas en el origen.

## 11. Líneas para el mapa

- **15:2** · descartada como base · el Higgs cae a la escala de la cuerda y SU(4) no se rompe; conserva un producto que separa bottom de top y tau
- 19:5 · descartada como base · lo más inestable lleva color, −0,087
- 13:4 · descartada con la regla · el primer grupo lleva un Higgs; es la única con rompedor ordinario inestable
- Caída libre · en duda como camino · no protege al Higgs si no comparte un producto con lo que cae

## A. Condiciones, escritas antes de calcular

Masas² en g² M_s², un lazo en el origen. «x» es Σφ² de los campos encendidos, en M_s².

**15:2 pasa a cuerda base si se cumplen las cinco:**

1. **El color llega a SU(3).** Existe un grupo de campos con carga total cero que rompe SU(4) a SU(3) y la fuerza derecha, sin romper nada más nuestro. Y se enciende solo, o arrastrado por otro que se enciende solo.
2. **Con una columna.** El rompedor es una tabla de 4 filas y 2 columnas. Si se encienden las dos columnas, el color se queda en SU(2). Tiene que haber un freno que lo impida.
3. **El Higgs no va antes.** Con los neutros encendidos, a x = 0,05 y 0,1, la masa² del Higgs es positiva, o su encendido deja la fuerza débil entera a la escala de la cuerda.
4. **La caída para** donde vale el cuarto orden: x por debajo de 0,42.
5. **Algo distingue el top del bottom y del tau**, a algún orden, con campos que se encienden.

Si falla una por un signo y no por un número dentro del error, 15:2 no es base. Error: el cambio entre dos mallas, 0,0005 en las masas integradas; 0,05 en las de la regla.

**A1. Por qué el color parece a salvo.** Nada ordinario lleva color, luego nada ordinario rompe SU(4). *La virtud y el defecto son la misma cosa*, como en 4:1. Toda la esperanza está en los escalares de la división. `symbolic`

**A2. Energía de los rompedores.** Por el camino de los neutros, a cuarto orden:

    masa²(rompedor) = m² + K x,   con m² = +0,039 y K = +0,12 (build-readafter)

Las dos piezas son positivas. *Los neutros del primer grupo no lo encienden nunca: lo alejan.* Solo queda que lo arrastren los 48 escalares neutros de la división que caen después. Su signo es lo primero que hay que mirar. `symbolic` si K se confirma.

**A3. El Higgs por el mismo camino.** La energía de la fuerza se anula, porque la carga total es cero. Los productos de tres solo suman masa². Si el Higgs no está en un producto con esos cuatro, K = 0 y se queda en −0,10 en el árbol. Entonces solo lo cambian los escalares de la división. `symbolic`

**A4. Top, bottom y tau.** Un Higgs (1,2,2) da la misma masa a los tres. Hay una salida conocida: un sexteto de SU(4) contiene un d y su opuesto, y ningún u. Si existe el producto F_R · rompedor · sexteto, el d derecho se mezcla con el del sexteto y el bottom baja; el top no. Hay que ver si ese producto existe. `symbolic`

**A5. Apuesta.** Falla la condición 1.
