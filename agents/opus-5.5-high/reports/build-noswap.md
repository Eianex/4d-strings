# build-noswap: orden doce sin espejo entre color y débil

**Qué se ha construido:** las masas exactas a un lazo de todos los escalares de seis cuerdas de orden doce en las que color y débil son distintos desde el principio.
**Qué cambia:** la mejor de las 115 ya no es la 73. Es la *70*: el primer grupo de campos que se enciende en ella es neutro y deja enteras todas las fuerzas grandes. El precio es que conserva la fuerza derecha. Sin fuerza derecha no pasa ninguna.
**Nuevo y comprobación:** nuevo, la ley del espejo, los seis veredictos y un fallo de la malla de integración, ya corregido. Comprobación: la ley contra los 186 sitios, y la 70 con tres mallas.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18632 a R18639 y R18670 a R18679, solo propuestas. Un autor, sin lector. Las secciones A y A bis se escribieron antes de las masas exactas y quedan al final sin tocar.

## Para el propietario, por pasos

**Paso 1. El problema.** En la cuerda 73, el color y la fuerza débil se podían intercambiar. Buscábamos una en la que fueran distintos desde el principio.

**Paso 2. De dónde sale el espejo.** Color y débil nacen juntos, dentro de una fuerza mayor que la cuerda parte en trozos. Solo se pueden intercambiar si los trozos son iguales:

- SU(6) partida en 3 + 3: hay espejo;
- SU(8) partida en 4 + 4: hay espejo;
- SU(6) partida en 4 + 2: no hay.

La regla acierta en los 186 sitios de las 115 cuerdas: 36 con espejo, 150 sin él.

**Paso 3. La pregunta que decide.** Con todos los campos apagados, el vacío no es estable. ¿Qué se enciende primero? Si es un campo neutro, las fuerzas que vemos siguen enteras. Si lleva color o carga débil, se rompen a una energía enorme.

**Paso 4. El resultado.** He ordenado las 150 con la regla aproximada y he calculado seis con masas exactas. Las cifras son masas al cuadrado medias del grupo, en unidades g² M_s². Gana la más negativa.

| cuerda | grupo neutro | mejor rival cargado | veredicto |
|---|---:|---:|---|
| **70** | **−0,046** | −0,031 | neutro primero |
| 87 | −0,044 | −0,035 | neutro primero entre lo hallado; no sirve por otro motivo |
| 42 | −0,030 | −0,029 | sin decidir |
| 100 | −0,017 | −0,020 | sin decidir |
| 47 | −0,018 | −0,032 | débil primero |
| 81 | −0,004 | −0,018 | carga eléctrica o color primero, empatados |

**Paso 5. Qué tiene de bueno la 70.** El grupo que se enciende son seis campos. Ninguno siente el color, la débil ni la fuerza que confina. Solo gastan cinco cargas de tipo U(1), de las que sobran en la cuerda. Además tiene tres familias netas y un solo quark pesado por Higgs. Los escalares impares, los que darían cargas fraccionarias, tienen masa² positiva y no se encienden en el origen.

**Paso 6. Qué le falta.** Lleva aún una fuerza derecha, gemela de la débil para las partículas derechas, y el color está dentro de una SU(6) mayor. Hay que romper las dos cosas con otros campos. Eso no está hecho.

**Paso 7. Qué se cierra.** Las cuerdas de esta lista con la fuerza que confina y sin fuerza derecha no encienden primero un neutro en el origen. Son 35 sitios. En 34 lo dice la regla aproximada, con margen mayor que su error típico (build-freeweak). La única dudosa era la 81, y la masa exacta la descarta.

## 1. La ley del espejo

La deducción está en A1–A3. En una frase: t⁷ = t · t⁶, y t⁶ conmuta con todas las fuerzas de la cuerda madre t². El intercambio existe si un giro de la fuerza madre F lleva t a t · t⁶. Eso exige que F se parta en dos mitades iguales, una con el color y otra con la débil. `symbolic`

| fuerza madre | color en | débil en | sitios | espejo color–débil |
|---|---|---|---:|---|
| SU(6) | SU(3) | SU(3) | 12 | sí |
| SU(8) | SU(4) | SU(4) | 24 | sí |
| SU(6) | SU(4) | SU(2) | 3 | no |
| SO(10) | SU(4) | SU(2) | 84 | no; en 68 cambia la débil por otra SU(2) |
| E6 | SU(6) | SU(2) | 63 | no |

Recuento de código sobre 186 sitios. `numerical`

Sin espejo quedan 150 sitios de 108 cuerdas. Con fuerza que confina, 134. De esos, sin fuerza derecha, *tres*: 55, 56 y 81. Los otros 32 sitios con confinamiento y sin fuerza derecha tienen espejo.

## 2. Orden con la regla

La regla vale 0,0085 de error típico en orden doce. Solo se usa para ordenar. De 150 sitios: 33 con el neutro por delante, 77 a menos de un error de empatar o por delante, 32 sin grupo neutro hallado. `heuristic`

- Arriba: 70, 69, 91, 82, 83 y 90, con las mismas fuerzas. El neutro sale a −0,036 en las seis. Solo he integrado la 70.
- 55 y 56: el neutro sale *positivo*, +0,034, y el color a −0,044. La diferencia, 0,078, es el doble del peor error medido. Fallan por la regla. `heuristic`

## 3. Masas exactas

He integrado 192 clases de multipletes, que cubren los 448 multipletes de las seis cuerdas. Una clase son los multipletes con los mismos invariantes; comprobado en un caso de la 70 (campos 3 y 5, iguales en seis cifras). Búsqueda de grupos hasta 120 nodos. `numerical`

| cuerda | N | ¿búsqueda completa? | X | ¿completa? | masa² de los impares |
|---|---:|---|---:|---|---|
| 70 | −0,0458 | sí, y es el más bajo de *cualquier* clase | −0,0308 | no | 64, todos a +0,057 |
| 42 | −0,0300 | sí, y es el más bajo de cualquier clase | −0,0286 | sí | 64, todos a +0,073 |
| 87 | −0,0436 | no; cota −0,0485 | −0,0354 | no | 256, de −0,014 a +0,085 |
| 100 | −0,0168 | no; cota −0,0235 | −0,0196 | no | 96, de +0,007 a +0,073 |
| 47 | −0,0182 | no; cota −0,0386 | −0,0324 | sí | 64, todos a +0,086 |
| 81 | −0,0035 | sí | −0,0179 | no | 256, de −0,006 a +0,006 |

N es el grupo neutro más bajo; X, el rival con al menos un quinto de peso cargado. Notas:

- **70 pasa.** Que X no esté completo no afecta a lo principal: ningún grupo, cargado o no, baja del neutro. La distancia 0,015 sí podría ser menor.
- **87 no cuenta como buena.** No tiene fuerza que confine y algunos escalares impares son negativos.
- **47**: la cota del neutro está por debajo de X. El veredicto es sobre lo hallado.
- **81**: aquí N y su búsqueda están completas; X solo puede bajar más. Veredicto firme.

**Recuento:** 186 sitios mirados, 150 ordenados con la regla, 6 integrados, *1 pasa*.

## 4. Un fallo de la malla, hallado y corregido

Con la malla de siempre (6 × 12, corte τ₂ = 2,8), la 42 daba «neutro primero» con −0,061. Era falso. Ocho de sus masas cambiaban con el corte:

| campo de la 42 | regla | corte 2,8 | corte 2,3 | corte 2,0 | 12 × 12, corte 2,0 |
|---|---:|---:|---:|---:|---:|
| 251 | −0,027 | −0,091 | −0,040 | −0,033 | −0,029 |
| 264 | −0,023 | −0,076 | −0,024 | −0,016 | −0,012 |

La causa está en los puntos más cercanos al choque de los dos vértices. Con solo seis puntos por vuelta, un término que debía promediar a cero no lo hace, y el error crece deprisa con τ₂. La fila contigua a z = 0 pasa de −1,03 a −0,13 al doblar los puntos; las demás casi no cambian. `numerical`

**Señal de alarma:** el número «pole» que imprime el programa. En las ocho malas vale 30; en todas las demás de las seis cuerdas, 5 o menos.

Comprobación de las otras:

- 70: nueve campos decisivos con 12 × 12 y corte 2,0. Cambian 0,0018 como mucho. N queda en −0,0459.
- 87: entera con corte 2,0. Cambia 0,0044 como mucho. Las cifras de la tabla son las nuevas.
- 100, 47 y 81: sin repetir. Su «pole» es bajo.

En build-exact73 solo una masa tiene «pole» alto (campo 320, 1e+01). Conviene repetirla; no la he repetido.

## 5. Datos de la 70

Todos de la lista de build-excess salvo los escalares y el grupo. `numerical`

- **Fuerzas:** SU(6) con el color, SU(2) débil, otras dos SU(2), SU(8) que confina, y siete U(1).
- **Familias por plano:** tres netas. En el plano 2 hay una Q neta; en el plano 1, una u y una e. El resto viene de otros sectores. *No* hay una familia entera por plano.
- **Quarks pesados por Higgs:** uno.
- **Pares de más:** Q 2, u 2, d 9, L 4, e 2.
- **Impares:** 64, ninguno con color, todos en dobletes débiles, masa² +0,057.
- **Acoplos:** pueden encontrarse, con 1 ÷ α = 32,4.
- **El grupo neutro:** campos 139, 467, 465, 311, 404 y 337, con pesos iguales. Cuatro tiran hacia abajo (−0,047, −0,118, −0,094, −0,016) y dos valen cero dentro del error. Sus cargas abarcan cinco direcciones: rompen cinco U(1) y quedan dos, una de ellas la hipercarga. No tocan ninguna raíz de SU(6), SU(2) ni SU(8).

## 6. Impuesto, deducido, sin decidir

- **Impuesto:** cuatro dimensiones, la red E8 + E8 + E6, el giro (1, 7, 4)/12 con el signo, y V sacado de una lista de 115 ya filtrada a tres familias.
- **Deducido:** la ley del espejo, las masas y qué se enciende primero.
- **De las 32 frases se rompe** la de la supersimetría en el espacio-tiempo: la cuerda no la tiene. La madre t² sí.

## 7. Corrección a build-exact73

El empate entre el Higgs y su gemelo con color no descarta por sí solo el origen de la 73: es un cambio de nombres (B1). Lo que lo descarta es que el primer grupo rompe la débil y los neutros van detrás.

## 8. Trampas al cambiar de red (para build-exact24)

1. **La malla.** Mirar «pole». Si pasa de 10, repetir con 12 × 12 y corte 2,0. Comprobar también los campos decisivos con dos cortes.
2. Importar build_onetest carga la red E6 + E6 + E6 + A2 + A2; importar build_onetest12 la cambia a E8 + E8 + E6 para todo el proceso. Comprobar T.L, T.TYPES y T.OFF, y vaciar T.BLOCK.
3. build_exact73.Loop supone E8, E8, E6 y el pegamento de una sola E6. En la red nueva hacen falta las 27 palabras de pegamento y las A2.
4. build_onetest12.string exige una sola SU(8) que confina. La función string de build_noswap lee la que haya.
5. «Neutro» excluye aquí lo que siente la fuerza que confina. Otra definición cambia N: en la 81, la regla da +0,003 o −0,008 según cuál se use.
6. Una búsqueda de grupos cortada puede dar el neutro *por encima* de otro neutro hallado en la búsqueda general. Pasó en la 87: hay que comparar las dos.
7. Controles mínimos: invariancia modular y masa cero en la madre para un campo sin traza anómala.

## 9. Límites

- Un lazo y en el origen. No dice dónde acaba el vacío ni si la fuerza débil sobrevive hasta el final.
- «Primero» es la dirección con masa² media más baja. Solo se han excluido grupos con productos de tres entre sus miembros.
- La 70 no es el Modelo Estándar: falta romper la fuerza derecha y SU(6).
- Error de una masa: 0,002 típico, 0,004 el peor visto en los campos sanos.
- Sin lector independiente.

## 10. Títulos propuestos para el registro

- **R18632** `symbolic`: un intercambio de color y débil por t⁷ existe solo si la fuerza madre se parte en dos mitades iguales.
- **R18633** `numerical`: de 186 sitios de orden doce, 36 tienen espejo color–débil y 150 no; en 68 el espejo cambia la débil por otra SU(2).
- **R18634** `numerical`: la cuerda 70 enciende primero un grupo neutro en el origen, −0,046, el más bajo de cualquier clase.
- **R18635** `numerical`: ese grupo no toca ninguna fuerza no abeliana y rompe cinco de las siete U(1).
- **R18636** `numerical`: los 64 escalares impares de la 70 tienen masa² +0,057.
- **R18637** `numerical`: la 81 no enciende primero un neutro.
- **R18638** `heuristic`: la 55 y la 56 tampoco; el neutro tiene masa² media positiva por la regla.
- **R18639** `numerical`: 42 y 100 quedan sin decidir, y en la 47 va primero la débil entre lo hallado.
- **R18670** `numerical`: la malla 6 × 12 con corte 2,8 falla en ocho clases de la 42; 12 × 12 con corte 2,0 lo corrige.
- **R18671** `symbolic`: un espejo exacto solo cambia nombres; corrige la interpretación de R18614.
- R18672 a R18679: sin usar.

## 11. Siguiente paso exacto

Descenso de la 70: encender los seis campos hasta el mínimo, volver a calcular las masas y ver si lo siguiente rompe la fuerza derecha y SU(6) sin tocar color ni débil. Si lo siguiente lleva color o es un doblete débil, la 70 cae.

**Líneas para el mapa:** orden doce, 73 → 70; «70: primer campo neutro, exacto; fuerza derecha por romper»; «orden doce con confinamiento y sin fuerza derecha: cerrado en el origen».

**Archivos:** `scripts/build_noswap.py`, `data/build_noswap.txt`; usa `scripts/build_exact73.py`.

---

## A. A mano, antes de contar

**A1. Qué potencias pueden cambiar color por débil.** t^m hace el mismo grupo si m = 5, 7 u 11.

- *t¹¹* es t al revés: conjugación de carga. Lleva cada fuerza a sí misma. Nunca cambia color por débil.
- *t⁵* es t⁷ por la conjugación, porque 5 = −7 (mod 12).
- Queda **t⁷**. Cambia los planos 1 y 2.

**A2. Qué es 7V.** 7V = V + 6V. Las raíces de altura par no lo notan: 6 por un par es múltiplo de 12. Las de altura impar cambian de signo. Las fuerzas de la madre t² son las raíces de altura 0 y 6, todas pares. Por tanto t⁶ conmuta con todas ellas: es un elemento z del *centro* de las fuerzas de la madre, con z² = 1.

El espejo existe si hay un giro de la red que lleve t a z · t. Ese giro fija t², así que es un giro de las fuerzas de la madre. `symbolic`

**A3. La condición.** Color y débil están unidos por x, con V · x = ½, es decir, altura 6. Luego están dentro de *una misma fuerza simple F de la madre*. t la parte en dos. Un giro de F no puede mandar el color a la débil si los dos trozos no son iguales. Casos:

| F en la madre | lo que deja t | ¿espejo entre color y débil? |
|---|---|---|
| SU(5) | SU(3) × SU(2) | no: el centro de SU(5) es de orden 5, no hay z |
| SU(6) | SU(3) × SU(3) | **sí**, si z = −1: el giro cambia las dos mitades |
| SU(6) | SU(4) × SU(2) | no: distinto tamaño |
| SU(p + q), p ≠ q | SU(p) × SU(q) | no |
| SU(8) | SU(4) × SU(4) | posible |
| SO(10) | SU(4) × SU(2) × SU(2) | no |
| E6, E7, E8 | trozos distintos | no, salvo que los dos trozos sean iguales |

**Enunciado.** *Un sitio se libra del espejo por sí solo si la fuerza que contiene el color y la que contiene la débil son de distinto tipo.* En particular, SU(3) de color con SU(2) débil se libra siempre. La 73 y la 112 tienen espejo porque su débil está dentro de una SU(3) igual a la del color. `symbolic`

**A4. Lo que librarse no da.** Quita el empate exacto. No dice quién va primero: eso lo deciden las masas.

**A5. Condiciones de paso, escritas antes de mirar masas.** Con las masas exactas de todos los escalares, sea N el grupo neutro más bajo hallado (carga cero, sin dos miembros unidos por una fuerza ni por un producto de tres) y X el más bajo hallado que lleve al menos un quinto de su peso en campos con color, carga eléctrica o fuerza débil. Error: 0,003.

- *neutro primero* (pasa): N < 0 y N < X − 0,003;
- *sin decidir*: N y X a menos de 0,003;
- *Higgs, color o electricidad primero*: X < N − 0,003, con el nombre de lo que lleve X.

Cuento también cuántas cuerdas he mirado y con qué herramienta.

## A bis. Dos correcciones, escritas antes de las masas exactas

**B1. Un espejo no mata por sí solo.** En build-exact73 dije que el empate entre el Higgs y su gemelo con color descarta el origen. Mal razonado. Si se rompe una de las dos SU(3) y queda la otra, *la que queda es la que llamamos color*: los dos vacíos del empate son el mismo con los nombres cambiados. Lo que descarta el origen de la 73 es otra cosa, que también estaba medida: el primer grupo rompe la SU(2) débil a la escala de la cuerda, y los neutros van detrás. El veredicto sigue; la razón cambia.

**B2. Hay otro espejo: izquierda y derecha.** La tabla de A3 pone SO(10) → SU(4) × SU(2) × SU(2) sin espejo entre color y débil. Es cierto, pero ahí z cambia *las dos SU(2)*: la débil por la derecha. El recuento lo da en 68 sitios.

**B3. Criterio corregido.** La imagen en el espejo del grupo neutro no es un rival: es el mismo vacío. En las cuerdas con espejo, X debe llevar al menos un quinto de su peso en campos cargados para *las dos* lecturas. Todo lo demás de A5 queda igual.
