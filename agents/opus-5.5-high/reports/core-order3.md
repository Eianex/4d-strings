**Decisión en 4D que cambia: dónde buscar la ley 26 → 10 → 4. No en una simetría nueva de la superficie de la cuerda que cambie el número crítico, sino en qué obliga a un giro de orden seis a completarse con dos planos más de energía cero.**

# core-order3: el operador de orden tres

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R10740–R10750, solo propuestas. Rama `opus-5.5-high/core-order3`. Un autor, sin revisar. Programa: [core_order3.py](../scripts/core_order3.py), fracciones exactas, pocos segundos.

## 1. En una página

**Resultado.** Existe un operador que lleva 1/24 a 1/72 y 1/48 a 1/144. Es una supercorriente que mezcla el plano del espacio-tiempo con un plano interno girado 1/6 de vuelta. Pero no es una ley que fije D: gira junto con el espacio-tiempo, así que no se puede imponer como la supersimetría del paso 2. La trialidad de SO(8) no es ese operador.

**Los pasos, con una sola regla.** Un campo está descrito por la fracción de vuelta que gana al rodear la cuerda y por su tipo, bosón o fermión. La regla es: *girar 1/p de vuelta más y cambiar el tipo divide la energía de vacío entre p.*

1. Paso 1. Un bosón sin giro: −1/24.
2. Paso 2. Se aplica la regla con p = 2. Aparece un fermión con giro 1/2: −(1/24) ÷ 2 = −1/48.
3. Paso 3. Se aplica la regla con p = 3 a los dos anteriores.
   - Del bosón de −1/24 sale un **fermión** con giro 1/3: −(1/24) ÷ 3 = −1/72.
   - Del fermión de −1/48 sale un **bosón** con giro 1/2 + 1/3 = 5/6, es decir, 1/6 en el otro sentido: −(1/48) ÷ 3 = −1/144.

El tipo cambia una vez por cada primo. Por eso 1/72 es de un fermión y 1/144 vuelve a ser de un bosón. Si no cambiara, 1/72 y 1/144 entrarían con el signo contrario. Y la regla vale giro por giro **solo para 2 y 3**: con 5 o 7 cada giro da un número distinto y solo la media es 1/p.

**Lo primero que falla.** El modo de 1/6 de esos cuatro términos es el del *bosón*. El signo del paso 2 elimina el vacío de energía −1/6, que es un taquión, y con él elimina también ese modo, porque un bosón no cambia el signo. Con ese signo, los cuatro términos solos se compensan con su *fermión* de 1/3. La cuenta es entonces (1/3) ÷ (1/12) = 4 direcciones, o sea **D = 6, no 4**. Para que haya un estado sin masa en 1/6 hace falta añadir dos planos más.

**Qué hace falta para D = 4.** Que esos dos planos no aporten energía y que den un fermión de 1/6. Eso fija sus giros: 1/6 y 1/3. Sale el (0, 1/6, 1/6, 1/3) de la pista, sin suponer que los mínimos coincidan ni que haya dos planos iguales.

| | Impuesto | Deducido | Qué lo tumbaría |
|---|---|---|---|
| Regla de los pasos | girar y cambiar de tipo a la vez | 1/48, 1/72, 1/144, sus tipos, y que solo 2 y 3 funcionan giro a giro | nada: es una identidad exacta |
| Operador | supercuerda, un plano interno girado 1/6 | supercorriente con modos en tercios que une cada campo con su imagen | que no cerrara: cierra, es un álgebra N = 2 con c = 6 |
| Los otros dos planos | D = 4, los cuatro términos, el signo del paso 2, energía cero del resto, primer fermión en 1/6 | giros 1/6 y 1/3, únicos | otra pareja con las mismas condiciones; no la hay |
| D = 4 | **sigue impuesto** | — | D = 6 cumple con los mismos cuatro términos |

## 2. La trialidad de SO(8)

La trialidad es la simetría de orden tres que permuta las tres representaciones de dimensión ocho: el vector 8v y los dos espinores, 8s y 8c.

| Pregunta | Respuesta | Estado |
|---|---|---|
| ¿Es simetría de la cuerda? | Solo de los ocho fermiones, como álgebra de corrientes. No de la cuerda entera. Las coordenadas X solo existen como vector, y la proyección conserva dos clases de tres (8v y un espinor). | simbólico |
| ¿Conmuta con la rotación del espacio? | No. La rotación tiene espines 0 y 1 en 8v y 1/2 en los espinores. | simbólico |
| ¿Entonces qué es? | Un cambio de descripción, entre la de Ramond–Neveu–Schwarz y la de Green–Schwarz. | literatura: [Tong y Turner](https://arxiv.org/abs/1906.07199), [Ooguri y Yin](https://arxiv.org/abs/hep-th/9612254), lección 3 |
| ¿Se puede imponer como simetría local? | Las sumas sobre signos que la realizan devuelven la misma teoría de los ocho fermiones con los nombres cambiados. No añaden campos ni quitan dimensiones. | literatura para lo primero ([1910.14046](https://arxiv.org/abs/1910.14046), sección 4; [2406.12151](https://arxiv.org/abs/2406.12151)); lo segundo es argumento |
| Con el signo de orden dos, ¿genera S3? | No. El signo (−1)^F es uno de los tres signos del centro, y la trialidad los permuta. Juntos generan **A4**, con 12 elementos. S3 sale con la operación que intercambia 8v y 8s, y todo junto da S4. | simbólico |
| ¿Explica 1/72 y 1/144? | **No.** Ni A4, ni S3, ni S4 tienen elementos de orden seis. La regla de los pasos exige que el 2 y el 3 conmuten, y aquí no conmutan. | simbólico |

**Lo que sí hace.** Un giro que la trialidad deja fijo tiene los mismos ángulos en 8v, 8s y 8c, con la forma (0, a, b, a + b). El (0, 1/6, 1/6, 1/3) es uno de ellos. Es la condición conocida de que quede una supersimetría en cuatro dimensiones, así que no aporta una causa nueva. La cuenta de planos quietos es de core-two.

**Una coincidencia que conviene no sobreinterpretar.** Si solo se tuercen los ocho fermiones con la trialidad, su energía pasa de −8/48 a −1/18 = −(1/24 + 1/72). Es exactamente un tercio. Sale porque los cuatro bosones equivalentes se reparten en uno suelto y un ciclo de tres. Pero con las ocho X quietas el total es −7/18. Los niveles van de 1/3 en 1/3, así que ese lado, solo, nunca llega a cero. Además X y sus fermiones dejan de girar igual.

## 3. El operador que sí funciona

Llamemos X₀, ψ₀ a los campos del plano del espacio-tiempo y X₁, ψ₁ a los del plano girado 1/6. Una barra indica el conjugado. El operador es

S = ψ₁ ∂X̄₀ + ψ̄₀ ∂X₁.

- Lleva el bosón X₀ al fermión ψ₁, y el fermión ψ₀ al bosón X₁. Son las dos flechas del encargo.
- En el sector girado sus modos son n ± 1/3. Al dar la vuelta gana una fase de orden tres, porque el signo antiperiódico y el sexto de vuelta suman 1/2 + 1/6 = 2/3.
- S, su conjugada, la energía y la carga J = ψ₁ψ̄₁ + ψ̄₀ψ₀ cierran un álgebra N = 2 con carga central 6. Mover sus modos de n + 1/2 a n ± 1/3 es justo el **flujo espectral de 1/6** del encargo. El vacío girado, con peso h = 1/12, va a un estado quiral con h = q/2 = 1/12 en valor absoluto.

**Los planos 1/6 y 1/3 también quedan explicados.** Entre ellos hay otra supercorriente, Q, con giro total 1/2 + 1/6 + 1/3 = 1. Tiene por tanto un modo cero, y Q² es la energía del par. Los modos de bosones y fermiones coinciden uno a uno y la energía es cero sin ajustar nada. El estado sin masa es Q aplicada al bosón de 1/6 del segundo plano: es su **compañero fermiónico**.

**Por qué no es una ley todavía.** S lleva el índice del espacio-tiempo. La supercorriente del paso 2, G = ψ·∂X, no lo lleva. Anular S como ligadura rompería la simetría de Lorentz. Además S gana una fase en el sector girado, así que conecta estados y no es una simetría que los conserve. Q tampoco es invariante: cambia de signo con el giro.

**¿Y si la imagen llevara el índice del espacio-tiempo?** Sería la lectura literal: un campo de cada tipo por dirección.

- Una fase de orden tres necesita un número complejo. Para que conmute con las rotaciones de n direcciones sin duplicar campos, n tiene que ser 2, porque solo las rotaciones del plano conmutan con otra rotación. Es una segunda razón, independiente de la energía, para D − 2 = 2. Con un signo, de orden dos, vale cualquier n.
- Falla en el primer nivel con masa. Un estado con masa en 4D necesita espines completos, por ejemplo −2, −1, 0, 1, 2. Aparecen solo +2 y −2 en una paridad, y +1 y −1 en la otra. Los dos sentidos del giro están sumados. Con cuatro dimensiones en vez de dos direcciones no hay ninguna fase que conmute con todas las rotaciones de Lorentz.

## 4. Candidatos comparados

«Número pedido» es la carga central de la materia que cancela los fantasmas. Los fantasmas de una corriente de espín s aportan ∓2(6s² − 6s + 1), con el signo opuesto si la corriente es fermiónica ([Hull](https://arxiv.org/abs/hep-th/9302110)).

| Candidato | ¿Cierra? | Número pedido | ¿Quita las normas negativas? | ¿Da la tercera división? |
|---|---|---|---|---|
| Virasoro (paso 1) | sí | 26 | sí, hasta c = 26 | — |
| N = 1 (paso 2) | sí | 15 | sí, hasta c = 15 | — |
| **Supercorriente S, flujo 1/6, sin imponerla como ligadura** | sí, N = 2 con c = 6 | sigue siendo 15 | sí, las del paso 2 | **sí** |
| N = 2 impuesta como ligadura | sí | 6 | dos dimensiones complejas, firma (2,2) | no: no es nuestro espacio-tiempo ([Marcus](https://arxiv.org/abs/hep-th/9211059)) |
| Corriente de orden tres | sus espines solo pueden ser 0, 1/3 o 2/3, más un entero | espín 1: baja 2 cada una | no estudiado | con espín 1 da cargas, no giros de X |
| Corrientes de espín 4/3 | sí, no local | 10, por estados nulos; la cuenta D·c₀ de 1991 da 12 | demostrado en un modelo de tres dimensiones con c = 5, a nivel árbol | no: da 1/3, no 1/6. Una versión crítica con 4D quedaba abierta ([Argyres y Tye](https://arxiv.org/abs/hep-th/9310131)) |
| W3 | sí, no lineal | 100 | no revisado aquí | no: sus modos son enteros |
| Corriente Φ·∂X de espín 7/6, de la conversación de origen | **no con la energía sola** | — | — | no |
| Trialidad | es un automorfismo, no una corriente | no lo cambia | no | no |
| Álgebra de orden tres con fantasmas libres, para salvar W | — | — | — | no: signo contrario (apartado 8) |

**La corriente de 7/6.** Al multiplicar una corriente ε·∂X por su conjugada, solo reaparece la energía total si el peso de ε es igual a su carga central, h = c. El fermión libre lo cumple: 1/2 = 1/2. El campo cúbico tiene h = 1/6 y c = 1. No cumple, y además aparece una corriente de carga. Argyres y Tye arreglan un fallo parecido con un término extra, pero aquí no hay ningún campo primario de peso 7/6 que añadir.

**Coincidencia útil.** El caso K = 4 de Argyres y Tye tiene por dirección el valor 2, primer nivel 1/3 y D = 6. Son los mismos tres números que dan los cuatro términos con el signo del paso 2. Coinciden los números; no he comprobado que sean la misma teoría.

## 5. Estadística y cargas

1. **El 3 no decide la estadística.** Un signo cuyo cubo es 1 solo puede ser +1. Bosón o fermión en el espacio-tiempo lo sigue decidiendo el elemento de orden dos. El cambio de tipo de la regla ocurre en la superficie de la cuerda. Un modo de 1/6 no es un espín de 1/6.
2. **El 3 da cargas en tercios.** Los estados que sobreviven tienen energías de los dos lados compatibles módulo 1. Un giro de orden tres permite tercios en cada lado y obliga a que se compensen.
3. **Color y carga eléctrica.** Si todo estado sin color tiene carga entera, la carga Q y la trialidad de color t (1 para un quark, 2 para un antiquark, 0 sin color) cumplen Q + t/3 = entero. Con el quark up, 2/3 + 1/3 = 1. Eso ata los tercios eléctricos al centro de orden tres del color.
4. **No es el mismo 3 que el del giro.** En el caso clásico de E6, un mismo sector girado contiene la familia completa: quarks con t = 1, antiquarks con t = 2 y leptones con t = 0. El número del sector no es la trialidad de color. Falta un puente entre ambos lados, y es el encargo de core-bridge.

Los puntos 1 a 3 son deducciones cortas bajo lo que dicen; el 4 es teoría de grupos conocida.

## 6. La dimensión crítica

- **Un giro es una simetría discreta. No tiene fantasmas.** El número pedido sigue siendo 15.
- En D = 4 la cuenta es 15 = 6 + 9. El 6 son las cuatro dimensiones, a 3/2 cada una. El 9 es interno, y se reparte en **3 del plano imagen y 6 del par de energía cero**.
- En el cono de luz son 12 = 3 + 3 + 6. El 6 de la pista es la carga central de los planos 1/6 y 1/3. Su energía efectiva es cero, pero sus campos están ahí.
- Por tanto el tercer paso **no da 4 solo: da 4 más una parte interna de carga 9**. Que el espacio-tiempo sea 4 y no otro valor hasta 10 no lo fijan los fantasmas.
- Si se quisiera repetir el patrón de 26 y 15, la cuenta D·c₀ pediría 4 × 2 = 8. Ninguna de las álgebras de la tabla pide 8. Es un objetivo para quien busque esa álgebra, no un resultado.

| Campos de los cuatro términos | carga usada (de 12) | carga que queda | vacío de los cuatro términos | modo permitido por el signo |
|---|---|---|---|---|
| D = 4 | 6 | 6 | −1/6 | 1/6, solo si se añade el par (1/6, 1/3) |
| D = 6 | 12 | 0 | −1/3 | 1/3, propio |

El caso D = 6 es solo un control: es un giro ordinario (0, 0, 1/6, 1/6) y no se sigue por ahí.

## 7. Veredicto

- **Mejor candidato:** el elemento de orden seis, que es el signo del paso 2 junto con el giro (0, 1/6, 1/6, 1/3), y sus dos supercorrientes: S, con modos en tercios, y Q, con modo cero.
- **Ya explica:** los cuatro términos y sus tipos, por qué 2 y 3, por qué el par restante no pesa y quién es el estado sin masa. Da también una razón para la pregunta de Astra sobre los dos mínimos: el bosón de 1/6 es la imagen del paso 2, y el fermión de 1/6 lo exige el signo que quita el taquión.
- **No explica:** por qué hay que girar, por qué el resto debe tener energía cero, ni D = 4 frente a D = 6.
- **Prueba que lo mataría como ley:** que ninguna condición de consistencia de la cuerda completa, con los dos lados, distinga (0, 1/6, 1/6, 1/3) de (0, 0, 1/6, 1/6). Hoy las dos pasan todo lo mirado aquí.

**Para Astra (R2449).** Su condición «ningún bosón más barato» descarta justo ese D = 6. Pero allí el bosón de 1/6 ya lo elimina el signo del paso 2, y el sector es sano. La condición hace todo el trabajo de elegir 4 y necesita una causa propia.

## 8. La prueba que pedía core-mode: ¿pueden los fantasmas salvar la gravedad?

core-mode deja tres clases: W (la del vector, con energía sobrante +1/3), A y Ā (materia, con energía 0). Preguntaba si los fantasmas de un álgebra de orden tres aportan −1/3 en W y 0 en A y Ā. **No pueden, si son fantasmas libres. Ese camino queda descartado.**

1. Si las corrientes son neutras, sus modos son los mismos en las tres clases. Aportan lo mismo en todas y no separan W de A.
2. Si las corrientes tienen carga de orden tres, sus modos se desplazan ±1/3 en A y Ā. Por la regla de los pasos, si aportan x en W, aportan −x/3 en A y en Ā.
3. Con un aporte neutro s, hace falta x + s = −1/3 y −x/3 + s = 0. La única solución es x = −1/4, s = −1/12.
4. Pero x sale siempre **positivo**: +1/6 por cada par de corrientes bosónicas y +1/12 por cada par de fermiónicas. El signo es el contrario al necesario.

Las corrientes de espín 4/3 no están cubiertas por esta cuenta, porque sus fantasmas no se conocen. Sus modos tratan A y Ā de forma distinta, así que tampoco encajan de manera directa.

**Lo que sí da −1/3 y 0 es materia corriente.** La misma cuenta, leída con campos físicos, pide 6 unidades que noten el orden tres y 2 que no. Son las 8 que core-mode había congelado, ahora con reparto 6 + 2. Hay que conservarlas, y entonces se vuelve a la supercuerda con interior de carga 9. El siguiente mejor operador es el del apartado 3.

**¿Es la trialidad?** No. Son dos treses distintos.

- En W, A y Ā el tres es una **suma de cargas**: A + A = Ā y A + Ā = W. Ninguna operación de orden tres las permuta respetando la suma; solo se pueden intercambiar A y Ā.
- En SO(8) el tres es una **permutación** de 8v, 8s y 8c. Allí las cargas suman de dos en dos: 8v + 8v da la clase neutra.

El tres útil para la materia es el primero.

## 9. Límites, comprobaciones y correcciones

- Un solo lado de la cuerda, campos libres, sectores antiperiódicos. No hay suma completa de sectores ni lado izquierdo.
- Las normas negativas y los fantasmas de espín 4/3 se citan; no se han demostrado aquí.
- La falta de espines completos se ha visto en un lado. No se ha probado si el otro lado podría compensarla, aunque en la cuerda libre cada lado lleva su propia rotación.
- Las energías por plano y la lista de giros son de Astra (CONSTRUCCION.md, sección 3) y del coordinador; se usan como datos y coinciden.
- Corrección a la pista: el modo de 1/6 que no tiene masa **no** es de ninguno de los cuatro términos, sino del fermión del plano 1/3. core-mode (R10700) llegó a lo mismo por su cuenta, contando estados.
- Corrección al encargo: el signo y la trialidad no generan S3, sino A4.
- Ejecutado: `core_order3.py` (todas las comprobaciones pasan) y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R10740 | A 1/p turn with change of worldsheet statistics divides the free vacuum energy by p, turn by turn only for p = 2, 3 (on average for p = 5, 7) | symbolic |
| R10741 | The cross-plane supercurrent S maps the terms 1/24, 1/48 to 1/72, 1/144; it closes N = 2 with c = 6, moded in n ± 1/3 (spectral flow by 1/6), and is not Lorentz invariant | symbolic |
| R10742 | The step-2 sign that removes the tachyon removes the 1/6 boson of the four terms; alone they give D = 6 with the 1/3 fermion | symbolic |
| R10743 | Four terms in D = 4, zero energy of the rest and a 1/6 fermion force the turns (0, 1/6, 1/6, 1/3) | symbolic |
| R10744 | The pair (t, 1/2 − t) has an integer-moded supercurrent and zero energy; the massless state is the partner of a 1/6 boson | symbolic |
| R10745 | Triality and the sign (−1)^F generate A4, with no element of order six; triality is not a symmetry of the light-cone string | symbolic |
| R10746 | One order-3 field per direction commuting with rotations needs D − 2 = 2, but its first massive level has no full spin multiplets | symbolic |
| R10747 | An order-three turn leaves the critical number at 15 = 6 + 3 + 6; D = 4 is not fixed by ghosts | symbolic |
| R10748 | The weight-7/6 current of the cubic model does not close on the stress tensor (needs h = c) | symbolic |
| R10749 | Free ghosts of order-three constraints give x in class W and −x/3 in A, Ā with x > 0, so they cannot supply −1/3 and 0; the missing part is 6 + 2 units of matter | symbolic |
| R10750 | The Z3 sum rule of W, A, Ā is not SO(8) triality: one adds charges, the other permutes classes | symbolic |

**Siguiente paso.** Dejar las álgebras nuevas y estudiar las 8 unidades que faltan. Buscar todos los conjuntos de tres funciones que se combinen con W, A y Ā de forma invariante, con energía −1/3 junto a W y 0 junto a A y Ā. Es un problema modular finito. Si la solución es única, el interior de carga 9 estaría deducido y no elegido. No está hecho.

El ajuste de niveles, por sí solo, no elige entre D = 4 y D = 6. Con la izquierda a −1/6, las dos derechas (−1/6 y −1/3) difieren en múltiplos de 1/6, que es lo que permite un giro de orden seis.

## Nota al integrar (29 de diciembre, integración 59)

- La prueba final decía que D = 4 y D = 6 pasaban todo. Un giro solo a la derecha las separa: el de D = 6 no cabe en ninguna red (R10789) y el de D = 4 sí (R10790). Es una clase útil, no una condición: M1 también gira a la izquierda (R10840).
- La solución única que se esperaba para completar W, A y Ā existe, y es la supercuerda de diez dimensiones (R10783).
