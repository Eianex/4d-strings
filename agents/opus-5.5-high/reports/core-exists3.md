**M50-26 CUMPLE LAS SEIS SUPOSICIONES QUE SE LEEN EN D = 4, A ORDEN MÁS BAJO, CON UN RETOQUE DE PALABRAS EN (O).** *Tal como está escrita, (O) falla en esa cuerda cuando la energía de antes y la de después no son iguales: aparece un logaritmo. En vuelo son iguales, y el logaritmo se va.* La ley no nota el cambio. (U) también se cumple, a un lazo; (A0) no se ha comprobado y en D = 4 no se usa. **Con la fuerza que medimos sigue sin saberse.**

> **Nota del 31 de diciembre de 2026, integración 103.** La lectura sigue en [core-exists4](core-exists4.md): en un mismo punto, con valores pequeños encendidos (R16928).

> **Nota del 31 de diciembre de 2026, integración 102.** Registrado como R16650 a R16657. El retoque de (O) está en core-final @ 6215f48f y en la séptima edición de [core-law](core-law.md) (R16489). El ejemplo se leyó con las palabras de 461cbfb6; *lo que se añadió después, (T) y el campo V, no se ha comprobado una por una en esta cuerda.* Programa repetido: misma salida.

- **Eslabón de la ley:** todos. Una lista que nadie cumple no dice nada. **Decisión en 4D que cambia:** qué palabras lleva (O), y si se puede decir que la ley tiene un ejemplo.
- **Impuesto:** las palabras de core-final @ 461cbfb6; la cuerda M50-26, que es un ejemplo y no una candidata; y, donde se dice, la teoría usual de superficies.
- **Deducido:** el estado de cada fila y cada suposición (sección 1); el retoque de (O); que la unión crece con la energía como una potencia.
- **Seguir o cerrar:** se cierra. Todas las casillas tienen estado, y ninguna que se use en D = 4 falla a orden más bajo.

# core-exists3: ¿cumple una cuerda de D = 4 la lista de hoy?

## Media página para el propietario

**Paso 1. La pregunta.** La ley pide once condiciones y ocho suposiciones. ¿Hay alguna cuerda de cuatro dimensiones que las cumpla? Miramos una que ya teníamos, M50-26. Tiene quarks zurdos con fuerza débil, como los nuestros. *No es nuestro mundo.*

**Paso 2. Una cuerda corta se une a una larga.** La ley supone que la larga solo nota unos pocos detalles, cada uno más débil que el anterior. Lo hemos calculado haciendo la corta 1000, 100 000 y 10 millones de veces menor.
- Si la energía de antes y la de después son iguales, la suposición se cumple.
- Si no son iguales, sobra un trozo. Ese trozo solo dice que la unión ocurrió *un poco antes o un poco después*.
- En un choque de verdad la energía es siempre igual. *Basta con escribirlo.*

**Paso 3. Con cuerdas giradas sale lo mismo.** Una cuerda girada un tercio de vuelta responde con su propio número, el que toca. No hay nada nuevo que añadir.

**Paso 4. Ir y volver.** Separarse es unirse al revés: en esta cuerda se cumple, porque por dentro ninguna probabilidad es negativa.

**Paso 5. Las cargas.** Todas las cuerdas, también las giradas y las pesadas, llevan cargas de color y de fuerza débil enteras. *Es exacto, con los valores apagados.*

**La frase honesta:** *«A orden más bajo, hay una cuerda de cuatro dimensiones que cumple la lista que la ley usa allí, en parte por cálculo, en parte por teoremas conocidos y en parte a mano. No es nuestro mundo, y con una fuerza como la nuestra no lo sabemos.»*

---

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16650 a R16657, propuestas. Mismo modelo que los autores de la ley y de core-exists2: no es una lectura de fuera. Programa: [core_exists3.py](../scripts/core_exists3.py), seis segundos; salida: [core_exists3.txt](../data/core_exists3.txt). No reclamo novedad.*

**Notación.** ε = largo de la corta; la larga mide 1 − ε y la que sale, 1. v = valores encendidos que dan masa a los quarks. h, c = coste y contenido del interior de un lado. G = pareja de la energía en el lado de 12 (peso 3/2).

**Por qué esta cuerda.** Una más simple con quarks de una mano, M50, falla F3: su color va dentro de un SU(6). En M50-26 ya están calculados el espectro, las cargas y las masas.

## 1. La tabla

**Programa** = calculado aquí o en un informe citado. **Teorema** = resultado publicado, con la fuente abierta. **Usual** = lo que dicen los libros, sin fuente abierta. **A mano** = argumento de este informe o del citado.

| Fila o suposición | Estado en M50-26 | Con qué | Qué falta |
|---|---|---|---|
| **1** cerrada | vale | construcción | – |
| **2** solo polos simples, que se parten en dos | vale | a mano + usual; teorema en casos más simples (3) | un teorema para patas giradas |
| **2** el primer término se parece a nuestro mundo | **no se sabe** | core-exists2, 4 | la cuerda con 1/α = 25 |
| **3** espacio plano | vale solo a orden más bajo | usual | a un lazo se espera que falle; energía sin calcular |
| **4** finitas cuerdas bajo cada masa; una etiqueta | vale | a mano (R15464) | – |
| **5** normas positivas | vale | a mano + usual | – |
| **(R)** ir y volver | **vale** | a mano sobre lo usual (3) | – |
| **7, (P)** la gravedad tira | vale: el mismo tirón para todas | a mano: por la norma del estado | – |
| **8** gluones, W y quarks | vale; la W sin masa, con v apagado | programa (R16204) | – |
| **9** relatividad | vale | usual | fuente para pesadas giradas |
| **11** una velocidad; **(W)** | vale | a mano; sin cambios desde core-exists2 | – |
| **(S′)** polinomios | vale | a mano (5) | cotas cuidadas para muchos campos |
| **12** un punto, sin marca | vale | a mano (R15464) | tres giradas a la vez, solo usual |
| **(J)**, «el álgebra» | vale | a mano (4) | – |
| **(J)**, «el cierre del álgebra» | vale | teorema para un lado; a mano para los dos | fuente para los dos lados juntos |
| **(O)**, literal | **FALLA** si la energía cambia | programa (2) | – |
| **(O)**, con «de igual energía» | **vale** | programa y a mano (2) | el lado de 12, solo a mano y con core-checkg |
| crecimiento de la unión (core-blind2) | vale: potencia, no exponencial | programa y a mano (2.4) | – |
| **13, (U)** | vale, con v apagado | programa (R16204) | – |
| **(A0)** | *no comprobada; en D = 4 no se usa* | usual | – |
| **Las cargas** | **vale, exacta,** con v apagado | programa (6) | – |
| **F1** | vale con cualquier v | programa | – |
| **F2** | vale con v **apagado** | programa | – |
| **F3** | vale con v **encendido**; con v = 0 falla | programa (R16205) | – |

**Los hechos no se leen todos en el mismo sitio.** F2, la 13 y las cargas, con v apagado; F3, con v encendido. *La lista lo permite: F2, (U) y las cargas dicen «antes de romperse la débil», y F3 habla de masas.*

## 2. (O): una cuerda corta que se une a una larga (R16650 a R16653)

### 2.1 Lado de 24, sin girar y girada

1. La unión se calcula con un mapa del plano, ρ = (1 − ε) ln z + ε ln(z − 1). La corta entra como un campo en z = 1. Las largas entran y salen por sus propias coordenadas.
2. *Ese cambio de coordenadas solo conoce h y c del interior.* Le da igual que la cuerda esté girada, salvo por el valor de h. Es la covariancia usual de los campos primarios.
3. Los coeficientes del cambio son series de ε, **menos uno:** la escala común, e^(ρ₀), con ρ₀ = ε ln ε − ε + … Ahí está el logaritmo.

**El logaritmo, por programa.** Pendiente = (elemento/valor en ε = 0 − 1)/ε. Si hubiera serie de potencias, sería constante:

| ε | sube 3 por la izquierda, y nada más | sube 3 y baja 3: energía igual |
|---:|---:|---:|
| 10⁻³ | 21,4 | −0,024 |
| 10⁻⁵ | 35,0 | −0,0004 |
| 10⁻⁷ | 48,9 | −0,000005 |

La primera columna crece como −3 ln ε. *El 3 es lo que cambia la energía.* Luego el trozo que sobra es ε ln ε · [H, C₂]: mover la unión un poco en el tiempo.

**El primer orden, girada y sin girar.** El gravitón se lleva dos cuantos de X, y el interior recibe dos. Mapa exacto contra la 𝒢 del Lema 4:

| Interior | mapa | 𝒢 = −(4h + c/2) |
|---|---:|---:|
| lado de 24, sin girar | −11 | −11 |
| lado de 24, girada un tercio, h = 1/3 | −12,3333 | −12,3333 |
| lado de 12, sin girar | −5,5 | −5,5 |
| lado de 12, girada un tercio, h = 1/3 | −6,8333 | −6,8333 |

*En la fila de 12 se prueba solo el cambio de coordenadas, no la unión entera.*

### 2.2 Lado de 12

1. En la unión hay una G, en z₀ = 1 − ε. La corta lleva ψ^e en z = 1. Están a distancia ε.
2. Su producto es G(z₀)ψ^e(1) = ∂X^e/(z₀ − 1) + :Gψ^e: + O(ε). Cada término siguiente trae una potencia más de ε.
3. El primero tiene peso 1. El segundo, peso 2, y contiene el giro ψ^kψ^e∂X^k y el término ψ^e por la G de dentro.
4. Los factores comunes van fuera, en N(ε). **Queda ε^(w − 2), contando los dos lados, con el mismo −2.** La versión corta de core-lesso, sin el −2, vale también.
5. El producto de dos campos con media vuelta no tiene media vuelta. *Por eso vale igual en cuerdas que son fermiones, y los campos de unión conmutan entre sí.* El giro conserva G, luego vale en las giradas.

*A mano. La parte libre la comprobó core-checkg, con 340 elementos.*

**¿Y dos uniones que se juntan?** Es otra pregunta. (O) habla de una sola cuerda corta. Cuando dos G se acercan, el choque diverge antes de continuarlo en los momentos. En [0906.3577](https://arxiv.org/abs/0906.3577) una manera de regularizar da el choque de cuatro usual sin añadir contactos. *Eso toca a la fila 2, no a (O).*

**Con qué cuerdas cortas.** Gravitón, gluón y W con v apagado. Con v encendido la W pesa: una cuerda corta con masa M lleva energía M²/ε, que crece sin límite, y (O) no la cubre. *La ley no lo pide.*

### 2.3 Las palabras que lo arreglan

Donde dice

> *between states of finite level,*

poner

> *between states of finite level **and equal energy, as for strings in flight with q_⊥ = q⁻ = 0***

**Qué lema lo nota: ninguno.** L4 y L6 leen elementos entre cuerdas en vuelo, con L₀ = a a cada lado antes y después. L2 F usa que los campos existen y conmutan, no la potencia. La deducción del −2 en core-lesso también se hace en vuelo. *Quien quiera leer (O) entre niveles cualesquiera tiene que permitir ε ln ε · [H, C₂].*

### 2.4 El crecimiento que pide core-blind2 (R16653)

*Pregunta:* ¿crecen los elementos de la unión, con la energía, menos que toda exponencial? **Sí: crecen como una potencia.**

- *Programa.* Dos cuerdas finitas se unen; se frena cada nivel con e^(−tN) y se mira la norma cuando t baja. Sale t^(−p). Por cada campo libre de un lado, p entre pasos vale 0,111, 0,118 y 0,121. Tiende a 1/8. *Una exponencial haría crecer p sin parar.*
- *Por qué 1/8, a mano.* El punto de unión da dos vueltas. Un punto así tiene peso c/16 en cada lado, y hay dos, el de unir y el de separar: c/8, con c = 1.
- *Con giradas, a mano.* La norma es un choque de cuatro en el límite en que dos puntos se juntan. Ahí manda el campo de menor peso, que es ≥ 0. Es siempre una potencia. La G del lado de 12 añade otra.

## 3. La fila 2 y (R) (R16654, R16655)

**Qué es teorema y qué es costumbre.**

| Trozo | Qué lo sostiene |
|---|---|
| un polo por cada cuerda intermedia, y simple | *Usual.* Al alargar un tubo, la integral da 1/L₀. [Witten, 1209.5461](https://arxiv.org/abs/1209.5461), lo escribe para la cuerda abierta y dice que las demás son iguales; no es un enunciado de teorema |
| simple, y no doble | *A mano.* Hace falta que L₀ se pueda diagonalizar. Con normas positivas y finitos estados por nivel, se puede |
| solo polos, en los choques de un interior libre | *Teorema* para las integrales básicas: [Brown y Dupont, 1910.01107](https://arxiv.org/abs/1910.01107): polos simples en los momentos, y el residuo es un producto. *Vale cerca de momento cero* |
| solo polos, con patas giradas | *A mano.* Cerca de cada borde el choque es una suma discreta de potencias; lejos es finito. Integrar da polos simples. No he abierto un teorema |
| las intermedias están en la lista | *Usual:* el producto de campos permitidos solo da campos permitidos |
| sin polos espurios | *Usual a este orden* |
| energía positiva | sin taquiones si L² > 2 en el plano de la línea (core-exists). *Con el toro pequeño puede haber uno* |

**(R).** La unión de tres cuerdas es un número entre tres campos del interior. En una superficie de norma positiva, leerla al revés da su conjugado: es la reflexión del plano en el círculo, z → 1/z̄. Los campos del interior de M50-26 son posiciones y fermiones libres de norma positiva, divididos por un giro que la conserva. **Luego (R) se cumple**, a momento real y, por continuación, a momentos conjugados.

- Ocurre también fuera de vuelo. *Así se cumple el uso callado que core-back señala en L2 F: el campo de separar es el adjunto del de unir.*
- Vale también (R0), la frase más pequeña de core-back.
- *Límite:* que las uniones con tres giradas formen una superficie así es lo usual; sus números no están calculados aquí.

[Pius y Sen, 1604.01783](https://arxiv.org/abs/1604.01783), prueban las reglas de corte para la teoría de campos de cuerdas. Dicen también que falta algo más para la unitariedad completa. *No lo uso como prueba de (R).*

## 4. (J), con las dos redacciones (R16656)

- **«El álgebra» (polinomios).** *Vale, a mano.* Toma un polinomio cuyos campos no llegan al borde del trozo, y que conmute con todo el trozo. Conmuta también con lo de fuera, luego con el anillo entero y con su energía. No depende del punto ni del tiempo. En una cuerda es, pues, un número, y la unión con el gravitón obliga a que sea el mismo en todas (core-blind2, sección 2).
- **«El cierre del álgebra».** *Vale.* Para un lado es un teorema: con un solo vacío, las álgebras de los trozos no tienen centro. Está enunciado en [Dong y Xu, math/0411499](https://arxiv.org/abs/math/0411499), sección 2, para redes de Möbius en general. El artículo trata justo redes de cargas divididas por un giro. Para los dos lados juntos, a mano.
- **¿Y los puntos fijos?** Los campos de las cuerdas giradas son campos con peso mayor que 0: no añaden ningún centro. *En qué punto fijo está una cuerda es cosa de la cuerda entera.* Tampoco es una etiqueta por plano: los campos que dan la vuelta al toro mezclan los tres puntos (programa: los 3 forman un bloque irreducible). Con la línea, los tres grupos del primer plano se distinguen por sus cargas.

**Lo que dijo Astra era justo:** no se sigue de que el sector no lleve etiqueta. Para el cierre se sigue de que solo hay un vacío: el único campo de peso 0 es el número 1 (R16202).

**Una nota para core-review37.** El punto 2.3 de core-blind2 admite otro camino, sin función analítica. Cada campo se parte en dos: un trozo cerca de la unión y otro lejos. El de lejos conmuta y pasa a la derecha. Así, lo que generan los campos de cerca desde V φ ya es invariante bajo todos. *Pide que la unión crezca como una potencia; en M50-26 ocurre. A mano, sin lector.*

## 5. (P), (W) y (S′)

- **(P),** «a orden más bajo en el momento»: el gravitón es ∂X^e ∂̄X^e, y da (e·p)² por la norma. Es el mismo número en cada cuerda, girada o no.
- **(W):** sin cambios.
- **(S′),** ahora para polinomios fijos. En un anillo largo, el trozo queda a distancia 1/ℓ. El choque de 2n campos con el estado del anillo tiende al de 2n campos con la calma, para cualquier n. Un polinomio fijo es una suma finita de esos choques: su temblor tiende al de la recta. Ahí es cero solo si el polinomio lo es. *Es la prueba de core-exists2, que ya hablaba de un O cualquiera.*

## 6. Las cargas (R16657)

1. Una fuerza está en la lista si su raíz r cumple: r por el giro de cargas y r por la línea son enteros. *Para las dos raíces de color y la débil, los productos son 0, 0 y 0 con el giro, y 1, 0 y 0 con la línea.*
2. Toda cuerda lleva carga P = (red E₈ + E₈) + k · (giro) + n · (línea), a cualquier masa.
3. Luego r · P es entero siempre. **Color y débil actúan en todo el espectro como representaciones completas, con la misma medida, que fija |r|² = 2.** Es exacto.
4. *Control:* los estados sin masa de los 14 sectores guardados dan solo −2, −1, 0, 1 y 2.
5. El quark zurdo es un doblete, N = 3: no es trivial para la débil.

Con v encendido, el color sigue exacto. La débil ya no: la W pesa. *La frase dice «antes de romperse la débil», y así se cumple.*

## 7. Límites

1. Un autor, mismo modelo que toda la cadena.
2. No calculado: ningún acoplo con tres giradas; la unión entera del lado de 12 en cuerdas giradas; la energía a un lazo de M50-26.
3. «Vale» quiere decir a orden más bajo. **La 2, como aproximación a un mundo con nuestra fuerza, no se sabe; la 3, a un lazo, se espera que falle.**
4. *Que una cuerda cumpla la lista no dice que la lista sea cierta en nuestro mundo.* Dice que no está vacía.
5. De Witten, Brown y Dupont, Pius y Sen, y Dong y Xu he leído los pasajes que cito, no el texto entero. De 0906.3577, el resumen, y la introducción por core-exists2.
6. Ejecutado: el programa y `ruff` sobre él. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16650 | M50-26 meets, at lowest order and in what was checked, the rows, (P), (W), (S'), (J), (R), (O) with one repair of words, (U) and the charges sentence of core-final 461cbfb6; (A0) not checked and not used in D = 4; the approximation clause of row 2 not known, row 3 only at lowest order | heuristic; spectrum, charges and the (O) controls numerical; extends R16200 |
| R16651 | (O) as worded fails on real strings between states of different energy: a term eps ln eps [H, C_2] appears, the joint moved in time; it vanishes at equal energy, so the words "and equal energy" repair (O) and no lemma changes | numerical (core_exists3.py) and symbolic by hand |
| R16652 | For a short graviton or force the coordinate change of a joining sees the interior only through its weight and content, so (O) holds on turned strings as on unturned ones, on both sides and with one common shift | first order numerical for the coordinate change; the side of 12 by hand |
| R16653 | The norm of the state made by a joining grows as a power of the energy cut, t^(-1/8) per free field and side, so its elements grow less than any exponential, as core-blind2 asks | numerical for free fields; by hand for turned strings |
| R16654 | Row 2 on M50-26: simple poles follow from a diagonal L_0 with discrete spectrum; a theorem is cited only for the basic genus-zero integrals, and turned legs rest on an argument by hand | heuristic |
| R16655 | (R) holds on M50-26, on and off flight, by reflection in a surface theory of positive norm | heuristic, by hand; standard |
| R16656 | (J) holds on M50-26 with both wordings; fields of the fixed points add no centre, and per plane the three fixed points form one irreducible block | literature for one side; by hand for both sides; block by exact program |
| R16657 | Colour and weak charges are whole on the full spectrum of M50-26, every sector and mass, with the values off | symbolic, exact; control on stored massless states |

**Dependencias:** R16650 de R16651 a R16657, R16200 a R16205 y R15464; R16651 y R16652 de R16320; R16656 de R16202; R16657 de R15701. Libres: R16658 a R16669.

**Mapa:** ninguna cuerda cambia. *M50-26: ejemplo de la lista, no candidata.*

## 9. Siguiente paso

Ninguno en esta línea. En core-final, sección 5: las palabras de 2.3 en (O) y, si (J) se queda, «el cierre del álgebra». *Lo que más ayudaría de otro modelo:* comprobar 2.2 en una cuerda girada del lado de 12.
