**Decisión en 4D que cambia: la quinta edición de la ley puede llevar el 1/6 solo como consecuencia de una frase añadida. *No* como condición, ni como algo que pida nuestro espacio plano.**

- **Eslabón de la ley:** el tercer paso, el precio 1/6 = 1/2 − 1/3.
- **Impuesto:** «cada término del lazo es cero», en la cuerda *antes* de romper la supersimetría. Lados 24 y 12, D = 4. Quarks con mano.
- **Deducido, con esas hipótesis:** una sola supercarga, carga común de nivel 3, valores enteros. Las fuerzas pagan 0; el Higgs y los quarks, 1/6. *No sale* el orden del giro, ni tres partes iguales, ni 1/72 y 1/144.
- **Seguir o cerrar:** *cerrado.* Las dos juntas aguantan. Lo que no aguanta es llamar a la frase «espacio plano»: es la supersimetría dicha de otra manera, y en el mundo de hoy no se cumple.

# core-flatsix: ¿obliga el espacio plano al 1/6?

**Veredicto. DEDUCIDO CON HIPÓTESIS: la cadena «cada término cero ⇒ 1/6». Para nuestro mundo se queda en PISTA.**

## Una página para el propietario

**La pregunta.** Los dos primeros precios, 1 y 1/2, tienen un motivo. El tercero, 1/6, se elegía. ¿Lo da el espacio plano?

**Los precios.**

> Paso 1. Vibrar: 24 × 1/24 = **1**
> Paso 2. Girar media unidad: 8 × (1/24 + 1/48) = **1/2**
> Paso 3. Repartir ese 1/2: 1/2 − 1/3 = **1/6**

*Los pasos 1 y 2 cuentan direcciones. El 3 no: reparte lo que ya había.*

**De dónde sale el 1/6.**

1. *Pido* que, en un lazo, los bosones y los fermiones se compensen en cada nivel de energía.
2. Hay un nivel donde el hermano del gravitón aporta +2. Solo una supercarga puede restar ese 2. **Luego hay supercarga.**
3. Los quarks tienen mano. Con dos supercargas no la tendrían. **Hay una.**
4. Esa supercarga lleva una carga interior, y todo su peso es esa carga. Así los bosones tienen carga entera.
5. Las fuerzas tienen carga 0 y pagan 0. El Higgs y los compañeros de los quarks tienen carga 1 y pagan **1/6**.

**¿Es este el motivo que faltaba?** *Solo a medias.* El punto 1 *es* la supersimetría, dicha con otras palabras. Y hoy no se cumple: nadie ha visto compañeros de la misma masa. Valdría para la cuerda antes de romperse.

**¿Cuánto explica de lo plano que es el espacio?** Entre la energía natural de la cuerda y la medida hay 118 potencias de diez.

| Compañeros a | En el mejor caso explica | Queda sin explicar |
|---|---:|---:|
| 3000 GeV | 58 | 61 |
| 1,5·10⁸ GeV, el techo de nuestras cuerdas | 39 | 79 |

*Lo corriente es peor: 29 y 20.*

**¿Duraría un microsegundo un mundo con energía de cuerda?** No: cambiaría en 10⁻⁴¹ segundos. *Pero la misma frase condena al nuestro.* Con compañeros a 3000 GeV y nada más, cambiaría en 3·10⁻¹³ segundos. En los dos casos falta algo que anule el resto. **No sirve para elegir.**

**Confianza.** *La cadena, demostrada a mano con hipótesis; casi toda es conocida (1988 y 2015). Los números, estimaciones. Un autor, sin revisar.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15660 a R15671, solo propuestas. Programa: [core_flatsix.py](../scripts/core_flatsix.py), un segundo; salida: [core_flatsix.txt](../data/core_flatsix.txt). **No reclamo novedad.** No digo que haya supersimetría en la naturaleza: sale de una hipótesis. Leído en su rama: [core-flat @ 6b27a40d](https://github.com/Eianex/4d-strings/blob/6b27a40d047d92d824c1a4d8ee72d4adf3e399a5/agents/opus-5.5-high/reports/core-flat.md).

## 1. Derivación propia

*He leído antes core-flat y core-price: no es una lectura a ciegas. Esta sección está escrita y guardada antes que las demás.*

**Notación.** Z = la suma de un lazo sobre *todos* los estados a lo ancho, bosones menos fermiones, sin el movimiento de avance. a(E_L, E_R) = bosones menos fermiones con energía izquierda E_L y derecha E_R. Las partículas tienen E_L = E_R. Los demás estados no son partículas, pero están en la suma. N = número de supercargas. n = campos interiores solo derechos de peso 1/2.

**Hipótesis de esta sección, dichas en llano:**

- **C1.** Lados 24 y 12, D = 4, espacio plano e interior con energías separadas.
- **C2.** Normas positivas y un solo vacío.
- **C3.** La lista es completa: cada estado de la suma es un campo de la superficie, y todos son locales entre sí.
- **C4.** Las compañeras de superficie van por la regla usual: vibraciones NS = bosones, R = fermiones, en todos los sectores.

### 1.1 Cada término cero ⇒ supercarga (R15660)

1. Si Z = 0 para todo τ, cada a(E_L, E_R) es cero. *Integrar en τ₁ fija E_L − E_R; lo que queda es una suma de exponenciales distintas en τ₂, que son independientes.*
2. Miro **una sola casilla:** E_L = −1, E_R = 0. Son los estados con el lado de 24 en su vacío.
3. *Bosones.* Con C2, peso izquierdo cero quiere decir campo solo derecho. De peso 1/2 hay 2 de la dirección a lo ancho y n del interior. Suman **2 + n**. Los 2 están siempre: son el gravitón sin su vibración izquierda.
4. *Fermiones.* 1/8 del espín exterior y 3/8 del interior. Con las dos manos, cada campo interior da **2**.
5. Cada uno de esos fermiones es una corriente solo derecha de peso 1. Por C3 está en la lista y es local con todos los campos. Su integral se conserva: es una supercarga. Así que son 2N.
6. 2 + n − 2N = 0. **N = 1 + n/2 ≥ 1.** ∎

*Vale en sectores girados o no, y para interiores que no son giros.* No usa el orden del giro. No hay más signos: con C4 ningún bosón de esa casilla puede restar.

**Al revés también.** Una supercarga junta cada bosón con un fermión de iguales E_L y E_R, luego Z = 0. Por tanto:

    cada término cero   ⇔   la casilla (−1, 0) es cero   ⇔   hay una supercarga

### 1.2 Materia con mano ⇒ una sola supercarga (R15661)

1. Si n ≥ 1, hay un campo interior solo derecho de peso 1/2. En los fermiones tiene un modo que no cuesta energía y cambia la mano, sin tocar las cargas de la izquierda.
2. Cada fermión sin masa tendría entonces su copia de la otra mano. *Es el argumento de la sección 2 de Banks, Dixon, Friedan y Martinec, abierto.*
3. Los quarks tienen mano. Luego n = 0 y **N = 1 exacto**. ∎

*El límite «con mano, N es 0 o 1» ya estaba en R15303, por otro camino.* Lo nuevo aquí es que el 0 lo quita la frase de 1.1.

### 1.3 Supercarga ⇒ carga común de nivel 3 (R15662)

La supercarga es (espín exterior) × (fantasma) × Σ, con Σ interior de peso 3/8.

1. En ⟨Q Q̄ Q Q̄⟩ los exponentes son enteros por C3. Los de fuera dan −1/4 − 3/4 = −1 entre manos opuestas, y −1/2 − 1/4 + 3/4 = 0 entre manos iguales.
2. Luego, con la escala fija, ⟨ΣΣ†ΣΣ†⟩ = [x(1 − x)]^(−3/4) R(x), con R sin cortes.
3. R no tiene polos en 0 ni en 1: allí manda el vacío, que es único. Entre dos Σ iguales el peso no baja de 0, y como los exponentes son enteros no baja de 1/2. Así R crece como mucho como x: R = 1 + r x.
4. Los dos límites con el vacío dan R(0) = 1 y R(1) = ±1. Luego r = 0 o r = −2.
5. El coeficiente de x es el cuadrado del acoplo de Σ a corrientes de peso 1: 3/4 + r. Con r = −2 sale −5/4, una norma negativa. **Queda r = 0 y 3/4.**
6. Existe pues una corriente J. El peso que lleva esa carga es (3/4)/2 = **3/8, todo el de Σ**. Si Σ lleva carga 3/2, el nivel de J es (9/4)/(3/4) = **3**. ∎

*Es la prueba de Banks y otros (su sección 3), abierta y rehecha. Cambio un paso:* ellos quitan el caso 1/2 del punto 3 con el álgebra de supersimetría; aquí lo quita la norma positiva.

### 1.4 Carga entera, y el precio (R15663)

1. Q es local con todo bosón. Los exponentes son −1/2 + q/2 si el bosón no tiene espín, y −1/2 − 1/2 + q/2 si es una fuerza.
2. Así que **q es entera en todos los bosones**: impar en los de espín 0, par en las fuerzas.
3. Una carga q pesa al menos q²/6. Una partícula sin masa tiene 1/2 en total en ese lado.
4. *Fuerzas:* el 1/2 lo gasta el índice de espacio. Queda q = 0. **Pagan 0.**
5. *Espín 0 sin masa, el Higgs entre ellos:* q²/6 ≤ 1/2 con q impar da q = ±1. **Pagan 1/6.** Queda 1/2 − 1/6 = 1/3 para lo demás.
6. *Fermiones sin masa:* q es semientera y q²/6 ≤ 3/8. Quedan ±1/2 y ±3/2. Con ±3/2 la carga gasta todo, y el lado derecho es Σ solo: son las compañeras de las fuerzas, sin mano neta.
7. Un quark con mano tiene pues q = ±1/2 y paga 1/8 + 1/24 = **1/6**. Su compañero, q = ±1, también 1/6. ∎

**No hace falta el signo de core-price (su hipótesis H2).** Allí la supercarga podía faltar en la lista y volver con un signo. Aquí está en la lista.

### 1.5 Los giros, y el artículo que discrepa (R15664)

**El lema 2.1 de core-flat se sostiene.** La media de det(1 − g) es 1 − n₄ + n₆ − n₄ + 1. Pide un grupo finito, cuatro cargas y determinante 1. *Es otra lectura de «término»:* cada giro por separado. La de 1.1 pide menos: cada nivel de energía, sumados todos los giros. Ya basta, así que **2.1 no hace falta para esta cadena**.

**¿Está probada la segunda versión, la de interiores que no son giros?** Sí, con C1 a C4, que core-flat no escribía enteras (sus límites decían «interiores unitarios con un solo vacío»). *El teorema publicado* ([Abel, Dienes y Mavroudi](https://arxiv.org/abs/1502.03087), II.B) da por hecho que quitar el gravitino quita también su estado de esa casilla. La cuenta de 1.1 no lo necesita.

**La discrepancia con [2102.00683](https://arxiv.org/abs/2102.00683).** Los autores dicen que no hay supercarga porque sus sectores girados cuelgan de una operación del lado de 24.

- *La he rehecho a mano en sus clases (1) y (2).* En el sector α = 4K, o 2K, esa operación ya no mueve nada a la izquierda. Solo deja el signo (−1)^β: por factor, (−1)^(Kβ) o e^(−iπKβ/2).
- El gravitino, que tenía el signo contrario, *sobrevive ahí*, con el lado de 24 en su vacío. El vacío repetido se descarta, y queda uno solo.
- *Estoy de acuerdo con R15622.* Para la clase (3) solo tengo 1.1: si su Z es completa y el vacío es único, hay supercarga.
- *A la cadena le daría igual tener razón o no en el nombre:* esas cuerdas tendrían la supercarga de 1.1, y con ella el 1/6. No lo he contrastado con los autores.

## 2. Dónde entra cada hipótesis

| Paso | Usa | ¿Está ya en la lista de core-law4? |
|---|---|---|
| Lados 24 + 12, D = 4 | sale de la lista y de los quarks | sí |
| **Cada término es cero** | – | **no.** La 3 se lee a orden más bajo |
| Vacío único, normas positivas | 4 y 5 | la 5 sí; la 4 admite varios vacíos y mira uno |
| Lista completa y local (C3) | que la suma de un lazo cierre | a medias: la 13 solo habla de cargas |
| Bosones y fermiones por la regla usual (C4) | 6 y 9, espín y estadística | de hecho sí; aquí la escribo |
| N = 1 | F2, el quark con mano | sí |

**Precio: una frase nueva y dos aclaraciones.** Y además *se pierde un ejemplo*: M50-26, la cuerda con la que core-exists enseñó que la lista no está vacía, no cumple la frase nueva (sección 4).

**Qué más sale, y qué no.**

| | ¿Sale? |
|---|---|
| 22 y 9 | No de aquí. Son 24 − 2 y 12 − 3, con D = 4 |
| Nivel 3 | Sí. Es 9 ÷ 3 |
| Tres partes iguales, 1/3 de la carga cada una | **No.** La quíntica cumple todo y no tiene tres planos |
| Orden del giro | **No.** Valen 3, 4, 6 y más. Puede no haber giro |
| 1/72 y 1/144 | **No.** Con supercarga el lado derecho empieza en 0; esos números son de una escritura |
| El 4 | **No.** El precio es 1/(10 − D): 1/2, 1/4 y 1/6 en D = 8, 6 y 4 (R15300 y siguientes, sin rehacer) |

*2 × (1/24 + 1/48 + 1/72 + 1/144) también da 1/6.* Es la fórmula del propietario y la cuenta es exacta. Pero la supercarga no produce esos cuatro sumandos: produce q²/6 con q = 1.

## 3. La fuerza honrada del argumento

### 3.1 «Cada término» contra «el total» (R15665)

| Se pide | Qué es | ¿Obliga a supercarga? |
|---|---|---|
| **a.** Cada término es cero | infinitas igualdades entre números enteros, también en estados que no son partículas | **sí** |
| **b.** Cada nivel de *partículas* está compensado | solo las casillas E_L = E_R | no lo sé |
| **c.** El total es cero | *una* igualdad entre números reales | no lo sé; sin ejemplo conocido en D = 4 |

*a* obliga a *b* y a *c*. *b* y *c* no se obligan entre sí como condiciones sobre funciones. Lo enseña J = 1/q + 196884 q + …, que es una función, *no una cuerda de D = 4:*

- J no tiene nivel de partículas, y su integral es **−8π**. Se cumple *b*, no *c*.
- J + 24 tiene integral 0 y no es cero. Se cumple *c*, no *a* ni *b*.

**Lo medido es *c*, y solo casi:** un total pequeño, en el vacío de hoy, con todas las contribuciones dentro. *Nadie ha medido a.* Es más: **hoy *a* es falsa.** El electrón no tiene compañero de su misma masa.

*La frase solo se puede pedir a la cuerda antes de que se enciendan los valores que rompen la supersimetría.* Eso no es nuestro espacio. **Aquí se corta la flecha «nuestro espacio es plano ⇒ 1/6».**

### 3.2 Cuánto de lo medido explica (R15666)

Energía medida: (2,2 meV)⁴ = 2,5·10⁻⁴⁷ GeV⁴. Masa de cuerda: 8,6·10¹⁷ GeV, con M_s = g M_P/2 (vacuum-energy) y 1/α = 25. **La distancia es de 118 potencias de diez.**

Rota la supersimetría, con compañeros de masa m, hay dos casos:

| m | Mejor caso, V ~ m⁴: explica / queda | Corriente, V ~ m² M_s²: explica / queda |
|---|---|---|
| 3·10³ GeV | 58 / 61 | 29 / 89 |
| 1,5·10⁸ GeV | 39 / 79 | 20 / 99 |

- *El encargo usaba solo m⁴.* Es el mejor caso: pide que la suma de masas al cuadrado se compense. Sin eso queda m² M_s². **Corrijo ese punto.**
- 1,5·10⁸ GeV es el techo que pide el Higgs en M1 con una parte ligera a 3000 GeV (core-m1scale). Mandan los pesados: *en nuestras cuerdas, un tercio en el mejor caso.*
- Son órdenes de magnitud, redondeados. Los factores como 1/(16π²) no están puestos.
- Aunque todo fuera perfecto arriba, faltan las energías del Higgs y del color, que la supersimetría rota no quita.
- *Un cero exacto a un lazo tampoco es lo medido.* Y existe otra vía a una energía pequeña sin supercarga: tantos bosones como fermiones sin masa (1502.03087). Allí lo pequeño sale de un tamaño que se elige.

### 3.3 ¿«Nuestro mundo no duraría un microsegundo»? (R15667)

Números de otros informes: M50, +0,116 M_s⁴ (core-m50); 610, −0,032 M_s⁴ (vacuum-energy). *core-zero* solo da el cero de la parte girada: el total de M50 sigue siendo +0,116.

1. Ritmo de cambio: H = √(V/3)/M_P. Con V = 0,116 M_s⁴ sale 1/H ≈ **10⁻⁴¹ s**.
2. *V positiva.* El espacio se estira y el dilatón cae. Como V ~ g⁴, cae deprisa: 1/g² crece como t^1,15 si va solo, y como t con radiación. En un microsegundo las fuerzas se debilitarían unas 10³⁵ veces o más. **El espacio seguiría; nuestras fuerzas, no.**
3. *V negativa.* El dilatón va hacia fuerza grande y el espacio se vuelve a cerrar en un tiempo parecido. *Argumento físico, sin calcular.*

**La frase es correcta con cuatro hipótesis:** (i) nada más anula esa energía; (ii) nada sujeta el dilatón; (iii) su tamaño es de orden uno en unidades de cuerda, con la fuerza de hoy; (iv) vale la gravedad de 4D a esa escala. *Frase buena:* «nuestras fuerzas no durarían».

**Pero prueba demasiado.**

| Energía sin anular | 1/H |
|---|---|
| M50 | 10⁻⁴¹ s |
| compañeros a 1,5·10⁸ GeV, mejor caso | 10⁻²² s |
| compañeros a 3000 GeV, mejor caso | 3·10⁻¹³ s |
| lo que haría falta para un microsegundo | V^(1/4) por debajo de 1,7 GeV |

Una cuerda supersimétrica rota *tampoco* duraría un microsegundo sin otra anulación. Si se admite que algo anula 61 potencias, no hay regla que prohíba anular 118. *La supersimetría deja menos trabajo por hacer. No es una prueba.*

## 4. Caza de contraejemplos (R15668)

Un contraejemplo sería una cuerda 24 + 12 con mano, cada término cero y otro precio. *Miro la casilla (−1, 0): 2 + n − 2N.*

| Cuerda | N | n | Casilla | ¿Cada término cero? | Precio |
|---|---:|---:|---:|---|---|
| B (R14682) | 0 | 0 | **+2** | no | sin precio común |
| R9591 | 0 | 0 | **+2** | no | 1/2, 1/6 y 1/8 |
| M50 | 0 | 0 | **+2** | no | 1/6 |
| Un tercio solo, con supercarga | 1 | 0 | 0 | sí | 1/6 |
| Quíntica | 1 | 0 | 0 | sí | 1/6 |

- **B.** Sus operaciones no dejan quieta ninguna carga ni ninguna dirección interior. Los sectores girados empiezan a la izquierda en 1/4 o más, y no llegan a esa casilla.
- **R9591.** Tiene materia que paga 1/8. Con supercarga pagaría 1/6: luego N = 0, también contando sectores girados. Entonces la casilla vale 2 o más.
- *De B y R9591 no conozco el total de la energía. No es cero término a término, y eso basta.* No son contraejemplos.
- **M50 enseña que la flecha no vuelve:** paga 1/6 y pesa +0,116 M_s⁴. *El 1/6 no pide espacio plano.*

No puede haber contraejemplo dentro de C1 a C4: la sección 1 es general.

## 5. Para la ley

**Recomendación:** no cambiar la condición 3, ni el recuento de 12 condiciones. Poner el 1/6 en un apartado de consecuencias opcionales, con esta frase:

> *Si además la cuerda, antes de encender sus valores, compensa bosones y fermiones en cada nivel, entonces es supersimétrica: tiene una sola supercarga, las fuerzas pagan 0, y el Higgs y los quarks pagan 1/6.*

**Impuesto:** «compensa en cada nivel». **Observado:** los quarks tienen mano. *No observado:* ningún compañero. **No escribir** «el espacio plano obliga al 1/6».

**Qué se gana sobre core-price.** Allí el 1/6 era «supersimetría o le falta un signo, y nadie lo fuerza». Ahora hay una frase física que elige la primera mitad y excluye la del signo. *Sigue sin forzarla nada medido.*

## 6. Correcciones a core-flat

1. **2.2, hipótesis.** Escribir C1 a C4. Faltaban la lista completa y local, y la regla de bosones y fermiones.
2. **2.2, fuerza.** No hace falta Z = 0 entera: basta *una casilla*. Y la vuelta también vale: es una equivalencia.
3. **2.1 y 2.2** usan dos lecturas de «término»: por giro y por nivel. La de 2.2 pide menos.
4. **Añadir:** con quarks con mano, n = 0 y N = 1 exacto.
5. **7.2.** Sigue en pie que no deduce el orden. *Añadir que sí da el precio 1/6.*
6. **R15622:** segunda lectura favorable en las clases (1) y (2). La (3), solo por el teorema.

## 7. Límites

- Orden más bajo para el espectro y un lazo para Z. Dos lazos, no mirado. Con una fuerza U(1) anómala puede aparecer energía ahí aunque haya supercarga.
- 1.3 usa C3 para los productos en la esfera. Lo doy como propiedad de una cuerda completa; no lo deduzco de Z.
- La sección 3 son estimaciones, con g_s y M_s de una sola fórmula. No he calculado ninguna energía de vacío nueva.
- *Abiertos y leídos:* [Banks, Dixon, Friedan y Martinec](https://inspirehep.net/literature/249342) (SLAC-PUB-4377, secciones 2 y 3), 2102.00683 (secciones 1 a 4) y 1502.03087 (II.B y II.C). *De memoria:* las fórmulas de H, de la caída del dilatón y de V ~ m² M_s² o m⁴.
- Ejecutado: `core_flatsix.py` y `ruff` sobre él. Ni pytest ni Lean.

**Para Astra, la junta exacta que atacar:** 1.1, puntos 3 a 5. *¿Puede haber en la casilla (−1, 0) un bosón que reste, o un fermión que no sea una corriente local de la lista?* Si no, la cadena está cerrada con C1 a C4.

## 8. Propuestas de registro

| ID | Title (in English) | Status |
|---|---|---|
| R15660 | In D = 4 with sides 24 and 12, a one-loop trace that vanishes for every tau is equivalent to one vanishing net number, at left energy -1 and right energy 0, and to the existence of a supercharge: 2 + n = 2N; hypotheses: discrete inner energies, positive norms, one vacuum, complete local spectrum, usual statistics | symbolic; known in substance (arXiv:1502.03087, II.B) |
| R15661 | If in addition quarks have a hand, n = 0 and N = 1 exactly | symbolic; literature for the zero-mode step |
| R15662 | That supercharge forces a current of level 3 that carries all the inner weight 3/8; the pole of weight 1/2 is excluded by positive norm | symbolic; literature (Banks, Dixon, Friedan, Martinec 1988, section 3), rederived |
| R15663 | Its charge is whole on bosons; massless forces have charge 0, every massless spin 0 has charge +-1, handed fermions +-1/2: prices 0, 1/6, 1/6, without the sign hypothesis H2 of R14742 | symbolic |
| R15664 | Second reading of R15622: in classes (1) and (2) of arXiv:2102.00683 the sector 4K or 2K repeats the unturned left side with the sign (-1)^beta and keeps a gravitino | symbolic, by hand; class (3) only through R15660 |
| R15665 | 'Each term zero', 'each particle level balanced' and 'total zero' are different conditions: J satisfies the second and not the third (integral -8 pi), J + 24 the third and not the others; the first is false in today's world | numerical, 1e-7, functions and not D = 4 strings |
| R15666 | Of the 118 powers of ten between string and measured vacuum energy, broken supersymmetry explains at best 58 with partners at 3 TeV and 39 at 1.5e8 GeV; 29 and 20 if the sum of squared masses does not cancel | heuristic, orders of magnitude |
| R15667 | An uncancelled one-loop energy of 0.116 M_s^4 changes space and strengths in 1e-41 s; but m^4 with partners at 3 TeV does so in 3e-13 s, so 'the world would not last' does not single out supersymmetry | heuristic |
| R15668 | Strings B, R9591 and M50 have net number +2 at (-1, 0), so their one-loop terms are not all zero; M50 pays 1/6 all the same, so the price does not imply zero energy | symbolic |
| R15669 | The chain gives neither three equal parts of the charge, nor the order of the turn, nor 1/72 and 1/144, nor D = 4 | symbolic; the quintic as counterexample |
| R15670 | VERDICT: 'each term zero at one loop' implies the price 1/6 with hypotheses, but the sentence is supersymmetry restated and is not what is measured; for our world it is a hint | verdict |
| R15671 | Asking it as a condition would remove M50-26 as the example that the list of conditions is not empty | symbolic |

**Dependencias.** R15660: ninguna. R15661: R15660. R15662: R15660. R15663: R15661, R15662. R15668: R14682, R9591, R15663. R15670: R15663, R15665 a R15667. R15671: R15460, R15668.

**Mapa.** Ningún modelo cambia de estado. **Siguiente paso:** ninguno en esta línea; al integrar, la frase de la sección 5 y las correcciones de la 6.
